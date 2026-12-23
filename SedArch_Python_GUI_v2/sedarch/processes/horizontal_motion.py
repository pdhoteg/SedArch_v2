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
"""Horizontal motion of the ground: the surface and the sediment columns
are moved east and north by displacement maps, one per time window.

Semi-Lagrangian advection on the fixed grid (Staniforth and Cote 1991):
the material that arrives at a node in a step is the material at its
departure point, found by iterating x_d = x - d(x_d) from the node. The
columns are not split, so each node takes the whole column of the node
nearest the departure point, and the part of a cell the material has
moved past that node is carried on to the next steps (a motion of less
than half a cell per step still adds up). A node whose departure point is
off the grid takes the column of the nearest edge node (the upstream side
fills the gap); a column that no node takes (where the ground converges)
leaves the record, and the budget counts it under lateral motion."""

from __future__ import annotations

import numpy as np

from .._jit import njit
from ..errors import InputError
from ..io.numbers import format_g
from ..numerics import REAL

ITERATIONS = 3  # departure point iterations


def motion_on(groups) -> bool:
    return len(groups) > 0


@njit
def _sources(dx, dy, ox, oy, src, nox, noy):
    """src[i]: the node whose column arrives at node i; nox, noy: the
    offset (cells) of the arrived material from node i"""
    nx, ny = dx.shape
    moved = False
    for iy in range(ny):
        for ix in range(nx):
            jx, jy = ix, iy
            kx, ky = ix, iy
            for _ in range(ITERATIONS):
                # departure point, cells relative to the node
                kx = ix + int(np.floor(0.5 - (dx[jx, jy] + ox[jx, jy])))
                ky = iy + int(np.floor(0.5 - (dy[jx, jy] + oy[jx, jy])))
                jx = min(max(kx, 0), nx - 1)
                jy = min(max(ky, 0), ny - 1)
            # material from (kx, ky) is now at k + o + d; off the grid
            # the edge column stands in for it and keeps its offset
            nox[ix, iy] = (kx - ix) + (ox[jx, jy] + dx[jx, jy])
            noy[ix, iy] = (ky - iy) + (oy[jx, jy] + dy[jx, jy])
            src[ix + iy * nx] = jx + jy * nx
            if jx != ix or jy != iy:
                moved = True
    return moved


class HorizontalMotion:
    def __init__(self, groups, cellside, nx, ny, log):
        self.groups = groups
        self.cs = float(cellside)
        self.nx, self.ny = nx, ny
        for i, g in enumerate(groups):
            for k in ('east', 'north'):
                m = getattr(g, k)
                if m is not None and m.shape != (1, 1) and \
                        m.shape != (nx, ny):
                    raise InputError(
                        f'[[horizontal_motion]] {i + 1}: {k} is '
                        f'{m.shape[0]} x {m.shape[1]} nodes; the model grid '
                        f'is {nx} x {ny}')
        self.ox = np.zeros((nx, ny))
        self.oy = np.zeros((nx, ny))
        self.lost = 0.0  # columns no node took
        g = format_g
        print(f'Horizontal motion: {len(groups)} window(s)', file=log)
        for i, m in enumerate(groups):
            parts = []
            for k in ('east', 'north'):
                a = getattr(m, k)
                if a is not None:
                    parts.append(f'{k} {g(a.min())} to {g(a.max())} m')
            print(f'  window {i + 1}: {g(m.start)} to {g(m.end)} ka, ' +
                  ', '.join(parts), file=log)

    def step_displacement(self, begin, end):
        """East and north displacement (cells) of each node over the step"""
        nx, ny = self.nx, self.ny
        dx = np.zeros((nx, ny))
        dy = np.zeros((nx, ny))
        b, e = float(begin), float(end)
        for m in self.groups:
            s, f = float(m.start), float(m.end)
            over = min(e, f) - max(b, s)
            if over <= 0:
                continue
            part = over / (f - s)
            for a, d in ((m.east, dx), (m.north, dy)):
                if a is not None:
                    d += a.astype(np.float64) * (part / self.cs)
        return dx, dy

    def sources(self, begin, end):
        """(moved, src) for the step"""
        dx, dy = self.step_displacement(begin, end)
        n = self.nx * self.ny
        src = np.arange(n, dtype=np.int64)
        if not (dx.any() or dy.any()):
            return False, src
        nox = np.zeros_like(self.ox)
        noy = np.zeros_like(self.oy)
        moved = _sources(dx, dy, self.ox, self.oy, src, nox, noy)
        self.ox, self.oy = nox, noy
        return moved, src
