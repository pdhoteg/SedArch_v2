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
"""Layers of sediment under every node of the grid.

Strata holds one array of thickness (m, pores included), indexed column,
layer, sediment. Every column has the same number of layers, and a layer
emptied by erosion keeps its place with no thickness, so the layer of a time
step has the same number everywhere. Under the layers lies the basement,
kept as fractions only: it can supply any amount.

Numbering
  column    c = iy * nx + ix for node (ix, iy)
  layer     layer j of the array (j = 0, 1, ...) is layer j + 1 of a result
            file, where layer 0 is the basement
  sediment  i = k * ncopy + t is class k from source t; without provenance
            ncopy = 1 and sediment and class are the same

The functions named ..._column work on one column and are compiled with
numba when it is there. They take lay (store[c]: all layers of the column,
also those not yet in use), n (strata.count, the layers in use) and rock
(strata.basement[c]). They compute in double precision. The methods of Strata do the same for the
whole map.
"""

from __future__ import annotations

import numpy as np

from .._jit import njit
from ..errors import InputError
from ..numerics import REAL

BLOCK = 16  # Layers added to the array when it is full
# A remainder of at most this part of the amounts it comes from is a rounding
# error, not sediment: it goes with the rest
DUST = 8.0 * float(np.finfo(REAL).eps)


# ---------------------------------------------------------------------------
# One column

@njit
def layer_thickness(lay, j):
    """Thickness (m) of layer j"""
    t = 0.0
    for i in range(lay.shape[1]):
        t += np.float64(lay[j, i])
    return t


@njit
def deposit_thickness(lay, n):
    """Thickness (m) of all layers above the basement"""
    t = 0.0
    for j in range(n):
        t += layer_thickness(lay, j)
    return t


@njit
def lay_column(lay, n, load):
    """Add the whole load (m of each sediment) to the top layer; returns the
    thickness laid down. load is left as it was."""
    t = 0.0
    for i in range(lay.shape[1]):
        lay[n - 1, i] = lay[n - 1, i] + load[i]
        t += np.float64(load[i])
    return t


@njit
def take_column(lay, n, rock, amount, load, use_rock):
    """Bulk erosion: take amount (m) from the top down, each layer giving its
    own composition, and add it to load. use_rock: the basement supplies what
    the layers lack. Returns the thickness taken."""
    nsed = lay.shape[1]
    if not amount > 0:
        return 0.0
    left = np.float64(amount)
    dust = DUST * left
    for j in range(n - 1, -1, -1):
        t = layer_thickness(lay, j)
        if t <= 0:
            continue
        if t <= left + dust:
            for i in range(nsed):
                load[i] = REAL(np.float64(load[i]) + np.float64(lay[j, i]))
                lay[j, i] = REAL(0.0)
            left -= t
            if left <= dust:
                return np.float64(amount) - left
        else:
            f = left / t
            for i in range(nsed):
                x = np.float64(lay[j, i])
                part = x * f
                lay[j, i] = REAL(x - part)
                load[i] = REAL(np.float64(load[i]) + part)
            return np.float64(amount)
    if use_rock:
        for i in range(nsed):
            load[i] = REAL(np.float64(load[i]) + rock[i] * left)
        return np.float64(amount)
    return np.float64(amount) - left


@njit
def take_sediments_column(lay, n, want, load):
    """Take up to want[i] (m) of each sediment from the layers, from the top
    down, and add it to load; the other sediments stay. The basement gives
    nothing here. want is lowered to what was not found. Returns the
    thickness taken."""
    taken = 0.0
    for i in range(lay.shape[1]):
        left = np.float64(want[i])
        if not left > 0:
            continue
        dust = DUST * left
        got = 0.0
        for j in range(n - 1, -1, -1):
            x = np.float64(lay[j, i])
            if x <= 0:
                continue
            if x <= left + dust:
                lay[j, i] = REAL(0.0)
                got += x
                left -= x
                if left <= dust:
                    left = 0.0
                    break
            else:
                lay[j, i] = REAL(x - left)
                got += left
                left = 0.0
                break
        want[i] = REAL(left)
        load[i] = REAL(np.float64(load[i]) + got)
        taken += got
    return taken


@njit
def top_fractions_column(lay, n, rock, out):
    """out: fractions of the topmost layer with sediment, or those of the
    basement. Returns the index of that layer (-1: the basement)."""
    nsed = lay.shape[1]
    for j in range(n - 1, -1, -1):
        t = layer_thickness(lay, j)
        if t > 0:
            for i in range(nsed):
                out[i] = np.float64(lay[j, i]) / t
            return j
    for i in range(nsed):
        out[i] = rock[i]
    return -1


@njit
def mean_fractions_column(lay, n, rock, depth, out):
    """out: mean fractions of the top depth (m) of the column, the basement
    included where the layers are thinner; a depth of 0 gives the topmost
    layer with sediment"""
    nsed = lay.shape[1]
    if not depth > 0:
        top_fractions_column(lay, n, rock, out)
        return
    for i in range(nsed):
        out[i] = 0.0
    left = np.float64(depth)
    for j in range(n - 1, -1, -1):
        t = layer_thickness(lay, j)
        if t <= 0:
            continue
        part = 1.0 if t <= left else left / t
        for i in range(nsed):
            out[i] += np.float64(lay[j, i]) * part / depth
        if t >= left:
            return
        left -= t
    for i in range(nsed):
        out[i] += rock[i] * left / depth


# ---------------------------------------------------------------------------
# All columns

@njit
def _take_map(store, n, basement, amount, load, use_rock, taken):
    nx, ny = amount.shape
    for iy in range(ny):
        for ix in range(nx):
            c = iy * nx + ix
            taken[ix, iy] = take_column(store[c], n, basement[c],
                                        amount[ix, iy], load[ix, iy],
                                        use_rock)


@njit
def _fractions_map(store, n, basement, depth, out):
    nx, ny = out.shape[:2]
    for iy in range(ny):
        for ix in range(nx):
            c = iy * nx + ix
            mean_fractions_column(store[c], n, basement[c], depth,
                                  out[ix, iy])


class Strata:
    """The layers of all columns and the basement under them.

    store      thickness (m), (columns, room, sediments); layers count and
               above are empty. The array is replaced when it grows: take it
               from here again after open_layer.
    count      number of layers in use, the same in every column
    basement   fractions, (columns, sediments), double precision
    """

    # flat bool per column, or None: rock of erodibility 0 lies at the top of
    # the rock there; turbidity currents and coastal events leave it
    hard = None
    # flat bool per column, or None: ground under the surface was worked over
    # in this step (rivers with belt_to_depth); the horizons there have sunk
    reworked = None

    def __init__(self, nx, ny, fractions, ncopy=1, reserve=0):
        """Columns with no layers on a basement of the given fractions: one
        value per sediment, or maps (nx, ny, sediments). They are scaled to
        add to 1. ncopy: copies of each class (one per source of
        [provenance]); reserve: layers to make room for at once."""
        f = np.asarray(fractions, np.float64)
        self.nx, self.ny = int(nx), int(ny)
        self.nsed = int(f.shape[-1])
        self.ncopy = int(ncopy)
        if self.nsed < 1 or self.ncopy < 1 or self.nsed % self.ncopy:
            raise ValueError(f'{self.nsed} sediments cannot be copies of '
                             f'classes from {self.ncopy} sources')
        self.nclass = self.nsed // self.ncopy
        self.count = 0
        self.store = np.zeros((self.ncol, int(reserve), self.nsed), REAL)
        self.basement = np.zeros((self.ncol, self.nsed))
        self.set_basement(f)

    @property
    def ncol(self) -> int:
        return self.nx * self.ny

    @property
    def layers(self):
        """The layers in use, (columns, count, sediments): a view"""
        return self.store[:, :self.count]

    def column(self, ix, iy):
        """The layers in use of one node, (count, sediments): a view"""
        return self.store[iy * self.nx + ix, :self.count]

    def as_map(self, a):
        """View of a (columns, ...) array as (nx, ny, ...)"""
        return a.reshape((self.ny, self.nx) + a.shape[1:]).swapaxes(0, 1)

    def load_map(self, load):
        """A load (m of each sediment) given as (nx, ny, sediments) or
        (columns, sediments), seen as (nx, ny, sediments); no copy"""
        if load.dtype != REAL:
            raise ValueError(f'the load is {load.dtype}, not {REAL.__name__}')
        if load.shape == (self.nx, self.ny, self.nsed):
            return load
        if load.shape == (self.ncol, self.nsed):
            return self.as_map(load)
        raise ValueError(f'a load of shape {load.shape} on {self.nx} x '
                         f'{self.ny} nodes with {self.nsed} sediments')

    def new_load(self):
        """An empty load, (nx, ny, sediments)"""
        return np.zeros((self.nx, self.ny, self.nsed), REAL)

    def _fraction_map(self, f, where, what):
        """Fractions (nsed) or (nx, ny, nsed) scaled to add to 1 at the nodes
        where (nx, ny; None: all)"""
        f = np.asarray(f, np.float64)
        shape = (self.nx, self.ny, self.nsed)
        if f.shape != (self.nsed,) and f.shape != shape:
            raise InputError(f'{what}: fractions of shape {f.shape} for '
                             f'{self.nx} x {self.ny} nodes and {self.nsed} '
                             'sediments')
        f = np.broadcast_to(f, shape)
        total = f.sum(axis=2)
        bad = ~((f >= 0).all(axis=2) & (total > 0) & np.isfinite(total))
        if where is not None:
            bad &= where
        if bad.any():
            ix, iy = np.argwhere(bad)[0]
            raise InputError(f'{what}: the fractions at node ({ix + 1}, '
                             f'{iy + 1}) must be 0 or more and not all 0')
        return f / np.where(total > 0, total, 1.0)[:, :, None]

    def set_basement(self, fractions):
        """Give the basement new fractions: one set, or a map"""
        f = self._fraction_map(fractions, None, 'basement')
        self.as_map(self.basement)[...] = f

    # Layers

    def reserve(self, layers):
        """Make room for this number of layers, so that opening them copies
        nothing"""
        room = self.store.shape[1]
        if layers > room:
            new = np.zeros((self.ncol, int(layers), self.nsed), REAL)
            new[:, :self.count] = self.store[:, :self.count]
            self.store = new

    def open_layer(self):
        """Add an empty layer on top of every column"""
        if self.count == self.store.shape[1]:
            self.reserve(self.count + BLOCK)
        self.count += 1

    def join_top(self):
        """Join the top layer to the one below it"""
        if self.count < 2:
            raise ValueError('there are no two layers to join')
        n = self.count
        self.store[:, n - 2] += self.store[:, n - 1]
        self.store[:, n - 1] = 0
        self.count = n - 1

    def drop_empty_top(self) -> bool:
        """Remove the top layer if it is empty in every column; returns
        whether it was"""
        if self.count == 0 or self.store[:, self.count - 1].any():
            return False
        self.count -= 1
        return True

    def add_between(self, old, new, fractions):
        """Open a layer from two surfaces (nx, ny): where new is higher, a
        deposit of the given fractions (one set, or a map); where it is lower,
        bulk erosion. Returns what was eroded, (nx, ny, sediments)."""
        rise = np.asarray(new, np.float64) - np.asarray(old, np.float64)
        if rise.shape != (self.nx, self.ny) or not np.isfinite(rise).all():
            raise InputError('the surfaces of a layer do not fit the grid')
        up = rise > 0
        f = self._fraction_map(fractions, up, 'layer')
        self.open_layer()
        self.lay((np.where(up, rise, 0.0)[:, :, None] * f).astype(REAL))
        return self.take(np.where(up, 0.0, -rise))[0]

    def rearrange(self, source, split=None):
        """Column c becomes a copy of column source[c], basement included; a
        column may be used more than once, or not at all. split
        (faults.ColumnSplit): column c gets the part split.share[c] of the
        layers, and the layers of column q join those of column
        split.joins[q], layer by layer"""
        src = np.asarray(source)
        if src.shape != (self.ncol,) or src.dtype.kind not in 'iu' or \
                src.min() < 0 or src.max() >= self.ncol:
            raise ValueError('rearrange needs one column number per column')
        if split is not None:
            q = np.flatnonzero(split.joins >= 0)
            joining = self.store[q, :self.count] * \
                split.moving[q][:, None, None]
        to = np.flatnonzero(src != np.arange(self.ncol))
        fm = src[to]
        self.basement[to] = self.basement[fm]
        if self.reworked is not None:
            self.reworked = self.reworked[src]
        for j in range(self.count):  # One layer at a time saves memory
            self.store[to, j] = self.store[fm, j]
        if split is None:
            return
        c = np.flatnonzero(split.share != 1)
        self.store[c, :self.count] = self.store[c, :self.count] * \
            split.share[c][:, None, None]
        if q.size:
            at, k = np.unique(split.joins[q], return_inverse=True)
            total = self.store[at, :self.count].astype(np.float64)
            np.add.at(total, k, joining)
            self.store[at, :self.count] = total

    # Sediment

    def lay(self, load):
        """Add a load to the top layer, all of it; returns the thickness laid
        down (nx, ny)"""
        self._needs_layer()
        load = self.load_map(load)
        self.as_map(self.store[:, self.count - 1])[...] += load
        return load.sum(axis=2, dtype=np.float64)

    def take(self, amount, use_rock=True, load=None):
        """Bulk erosion of amount (m; a number or a map) from the top down.
        The sediment is added to load (None: a new one). use_rock: the
        basement supplies what the layers lack. Returns (load, thickness
        taken)."""
        out = self.new_load() if load is None else load
        taken = np.zeros((self.nx, self.ny))
        _take_map(self.store, self.count, self.basement, self.full(amount),
                  self.load_map(out), bool(use_rock), taken)
        return out, taken

    def top_fractions(self):
        """Fractions of the topmost layer with sediment of every node (the
        basement where there is none), (nx, ny, sediments)"""
        return self.mean_fractions(0.0)

    def mean_fractions(self, depth):
        """Mean fractions of the top depth (m) of every node, the basement
        included, (nx, ny, sediments)"""
        out = np.zeros((self.nx, self.ny, self.nsed))
        _fractions_map(self.store, self.count, self.basement,
                       np.float64(depth), out)
        return out

    def deposit(self, first=0, last=None):
        """Thickness of each sediment in the layers first to last - 1 (None:
        to the top), summed, (nx, ny, sediments), double precision"""
        last = self.count if last is None else min(last, self.count)
        return self.as_map(self.store[:, first:last].sum(axis=1,
                                                         dtype=np.float64))

    def thickness(self):
        """Thickness of the layers above the basement, (nx, ny)"""
        return self.deposit().sum(axis=2)

    def layer_map(self, j):
        """Thickness of layer j, (nx, ny)"""
        if not 0 <= j < self.count:
            raise IndexError(f'layer {j} of {self.count}')
        return self.as_map(self.store[:, j].sum(axis=1, dtype=np.float64))

    def inventory(self):
        """Thickness of each sediment summed over all layers and columns (m;
        times the cell area: the volume)"""
        return self.deposit().sum(axis=(0, 1))

    def by_class(self, a):
        """Sum of the copies of each class along the last axis"""
        a = np.asarray(a)
        return a.reshape(a.shape[:-1] + (self.nclass, self.ncopy)).sum(-1)

    def by_source(self, a):
        """Sum of the classes of each source along the last axis"""
        a = np.asarray(a)
        return a.reshape(a.shape[:-1] + (self.nclass, self.ncopy)).sum(-2)

    def full(self, a):
        """A number or a map as a (nx, ny) array in double precision"""
        out = np.empty((self.nx, self.ny))
        out[...] = a
        return out

    def _needs_layer(self):
        if self.count < 1:
            raise ValueError('open a layer before sediment is laid down')

    # Save and restore (pickle: the checkpoints)

    def __getstate__(self):
        d = dict(self.__dict__)
        d['store'] = self.store[:, :self.count].copy()
        d['room'] = self.store.shape[1]
        return d

    def __setstate__(self, d):
        d = dict(d)
        room = d.pop('room')
        self.__dict__.update(d)
        self.reserve(room)

    def copy(self):
        """An independent copy"""
        new = object.__new__(Strata)
        new.__setstate__(self.__getstate__())
        new.basement = self.basement.copy()
        return new
