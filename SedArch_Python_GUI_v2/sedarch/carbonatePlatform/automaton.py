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
"""The occupancy automaton of carbonate factories (Burgess 2013, as
Hidding et al. 2026, Sect. 2.3, give it).

Every node is empty (0) or held by one factory (1, 2, ...). In each move
every node counts the other nodes held by each factory f in the square of
side 2 reach_f + 1 centred on it (default reach 2: 5 x 5):
- a held node stays held while the count of its own factory is within its
  `survive` range (default 4 to 10), else it becomes empty;
- an empty node is taken by the first factory, in the order of priority,
  whose count is within its `colonise` range (default 6 to 10); with
  colonise_by "production" (the 2025 CarboCAT) by the one of those that
  makes most at the node's water depth (ties: the last factory).
With covered_nodes "recolonise" (the 2025 CarboCAT) a held node on which
transport laid sediment since the last move is judged as an empty one:
it keeps or changes its factory only by the colonise rule (it still counts
for its neighbours as held).
A factory can neither hold nor take a node where it is not allowed (too
deep, wrong wave energy). All nodes move at once (from the state before
the move). The order of priority turns by one place each move (a fixed
round robin), so that no factory is favoured. Beyond the grid the square
is mirrored, wrapped or empty (`edges`, each axis on its own). Nodes out of the move (dry nodes
with on_exposure "dormant" or "empty") neither change nor count. With a
depth limit L a neighbour whose water depth differs by d counts
1 - d / L (1 above 0.9, nothing beyond L). The start is random: each node
empty or held by any factory with equal chance.
"""

from __future__ import annotations

import numpy as np

from .._jit import njit

MIRROR, WRAP, CLOSED = 0, 1, 2
RADIUS = 2  # the 5 x 5 square


@njit
def _index(i, n, mode):
    """Index of i within 0..n-1, or -1 for an empty outside node"""
    if 0 <= i < n:
        return i
    if mode == WRAP:
        return i % n
    if mode == MIRROR:
        if n == 1:
            return 0
        p = 2 * (n - 1)
        i = i % p
        if i < 0:
            i += p
        return i if i < n else p - i
    return -1


@njit
def move_full(state, priority, reach, survive, colonise, allowed, active,
              depth, depth_limit, mode, out, own_count, mode_y=-1,
              rate=None, covered=None):
    """One move from state (nx, ny) into out.
    reach (nf+1) cells of each factory (index 0 unused); survive, colonise
    (nf+1, 2) ranges; allowed (nx, ny, nf+1) bool; active (nx, ny) bool:
    nodes in the move; depth (nx, ny) water depth (used if depth_limit >
    0); own_count (nx, ny) out: count of the factory held after the move
    (from the state before it), 0 for empty nodes. mode: the edges along
    x, mode_y those along y (-1: as along x). rate (nx, ny, nf+1): if
    given, an empty node goes to the colonising factory of the largest
    rate there instead of by priority. covered (nx, ny) bool: if given,
    held nodes marked True take the colonise rule instead of survival."""
    if mode_y < 0:
        mode_y = mode
    nx, ny = state.shape
    nf = priority.shape[0]
    rmax = 0
    for f in range(1, nf + 1):
        if reach[f] > rmax:
            rmax = reach[f]
    count = np.zeros(nf + 1)
    for iy in range(ny):
        for ix in range(nx):
            me = state[ix, iy]
            own_count[ix, iy] = 0.0
            if not active[ix, iy]:
                out[ix, iy] = me
                continue
            for f in range(nf + 1):
                count[f] = 0.0
            for dy in range(-rmax, rmax + 1):
                jy = _index(iy + dy, ny, mode_y)
                if jy < 0:
                    continue
                for dx in range(-rmax, rmax + 1):
                    if dx == 0 and dy == 0:
                        continue
                    jx = _index(ix + dx, nx, mode)
                    if jx < 0 or not active[jx, jy]:
                        continue
                    g = state[jx, jy]
                    if g == 0:
                        continue
                    if abs(dx) > reach[g] or abs(dy) > reach[g]:
                        continue
                    w = 1.0
                    if depth_limit > 0.0:
                        d = abs(depth[ix, iy] - depth[jx, jy])
                        if d >= depth_limit:
                            w = 0.0
                        else:
                            w = 1.0 - d / depth_limit
                            if w > 0.9:
                                w = 1.0
                    count[g] += w
            if me > 0 and (covered is None or not covered[ix, iy]):
                n = count[me]
                if survive[me, 0] <= n <= survive[me, 1] and \
                        allowed[ix, iy, me]:
                    out[ix, iy] = me
                    own_count[ix, iy] = n
                else:
                    out[ix, iy] = 0
            elif rate is None:
                out[ix, iy] = 0
                for k in range(nf):
                    f = priority[k]
                    n = count[f]
                    if colonise[f, 0] <= n <= colonise[f, 1] and \
                            allowed[ix, iy, f]:
                        out[ix, iy] = f
                        own_count[ix, iy] = n
                        break
            else:
                out[ix, iy] = 0
                top = 0.0
                for f in range(1, nf + 1):
                    n = count[f]
                    if colonise[f, 0] <= n <= colonise[f, 1] and \
                            allowed[ix, iy, f] and rate[ix, iy, f] > 0.0 \
                            and rate[ix, iy, f] >= top:
                        top = rate[ix, iy, f]
                        out[ix, iy] = f
                        own_count[ix, iy] = n


def move(state, priority, survive_lo, survive_hi, colonise_lo, colonise_hi,
         mode, out):
    """One move with the same rules for every factory, 5 x 5, all nodes
    in, nothing forbidden"""
    nf = priority.shape[0]
    reach = np.full(nf + 1, RADIUS, np.int64)
    surv = np.tile(np.array([survive_lo, survive_hi], np.float64),
                   (nf + 1, 1))
    col = np.tile(np.array([colonise_lo, colonise_hi], np.float64),
                  (nf + 1, 1))
    allowed = np.ones(state.shape + (nf + 1,), np.bool_)
    active = np.ones(state.shape, np.bool_)
    depth = np.zeros(state.shape)
    own = np.zeros(state.shape)
    move_full(state, priority, reach, surv, col, allowed, active, depth,
              0.0, mode, out, own)


def start(shape, nfactory, seed):
    """Random start: each node 0 (empty) or 1..nfactory, equally likely"""
    rng = np.random.default_rng(seed)
    return rng.integers(0, nfactory + 1, size=shape).astype(np.int16)


def mode_of(edges):
    return {'mirror': MIRROR, 'wrap': WRAP, 'closed': CLOSED}[edges]


def neighbour_factor(n, rng):
    """Production factor of a node with n like neighbours (Burgess 2013):
    0 below lo, rising linearly to 1 at opt, falling to 0 above hi.
    rng = (lo, opt, hi)"""
    lo, opt, hi = rng
    n = np.asarray(n, np.float64)
    up = (n - (lo - 1)) / max(opt - (lo - 1), 1e-12)
    down = ((hi + 1) - n) / max((hi + 1) - opt, 1e-12)
    f = np.where(n <= opt, up, down)
    return np.where((n < lo) | (n > hi), 0.0, np.clip(f, 0.0, 1.0))
