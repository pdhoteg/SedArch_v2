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
"""Tides ([tide]): tidal currents from the tidal prism, erosion where they are
fast, and settling of the load where the water is quiet.

Water. Around the mean sea level the water rises and falls by range (m) every
period T (h), everywhere at once. Each wet node (ground below high water)
stores a prism, the water it takes between low and high water. In half a
period the prisms cross the grid to the sea, which is the deep water on the
grid edges. The flow is slow enough for friction alone to balance the slope
of the water, the usual approximation for tidal basins (Rinaldo et al. 1999,
Water Resources Research 35, 3887-3904). In the form of Mariotti and Murshid
(2018, Journal of Marine Science and Engineering 6, 154, eq. 1-3)

    |U| U ~ h^(4/3) grad(eta),   div(h U) = prism / (T/2)               (1)

with U the mean velocity over a half period, h the mean depth over the tide
(at least MIN_DEPTH) and eta the water level: Manning friction, with the
local speed. (They set |U| to one value for the whole basin, which sends far
too much water through the deep places.) The friction factor drops out of
h U. The conveyance of a face is the harmonic mean of its two nodes. The peak
velocity of the sine-shaped tide is pi/2 |U|, at most the critical velocity
sqrt(g h) (tidal flow is subcritical): TIDE_VELOCITY_MAP (m/s).

Sea. The sea begins at the wet edge nodes deeper than open_depth below the
mean sea level; if there are none, at all wet edge nodes; if there are none
either, at the nodes deeper than open_depth. Deep water inside the grid is
not sea: it has its prism and its current as any other node, so that a place
that is scoured below open_depth does not draw in the water around it.

Erosion. Where the peak velocity u is above the critical velocity uc of a
sediment its grains are eroded at factor * f * (u^2/uc^2 - 1) m/ka, f the
fraction of the sediment at the top, but not below the depth at which the
peak flow would just reach uc. The channel comes to fit the prism it
carries: the relation of prism and cross-section of tidal inlets (O'Brien
1931, Civil Engineering 1, 738-739; Friedrichs 1995, Journal of Coastal
Research 11, 1062-1074). f is that of the active layer, the top mixing_depth
of the bed (Hirano 1971), and what the current leaves behind covers the rest:
once it is mixing_depth thick, nothing below it is taken.

Load. The tide carries the load c (m of sediment per unit of area) to and fro
along the current and mixes it across. Over many tides this is a diffusion
of the concentration c/h:

    S c - (T/2) div(h K grad(c/h)) = c0                                 (2)

c0 the load taken up in the step, S the part of the load that settles in half
a period: (1 - u^2/uc^2) min(1, ws T/2 / h) where u is below uc, else 0 (ws
the settling velocity). S c is what is laid down. K has two axes:
  along the current   K = U^2 T/2, tidal dispersion (Mariotti and Murshid
                      2018, eq. 11-12, with their factor 1; they give it for
                      the two grid axes, here it is the tensor U U T/2, the
                      same for every direction of the current). It is the
                      square of the tidal excursion U T/2 over a half period;
                      excursion (m), if given, is the longest excursion.
  across, everywhere  K = 0.6 h u*, the transverse mixing of natural channels
                      (Fischer et al. 1979, Mixing in Inland and Coastal
                      Waters), u* = 0.05 U, the shear velocity.
On the grid K across is at least K along / FINEST^2, because a grid cannot
hold a direction more closely; for nodes of 100 m or more this limit rules.
(2) is discretised with Selling's decomposition of K (Fehrenbach and Mirebeau
2014, Journal of Mathematical Imaging and Vision 49, 123-147): three pairs of
neighbours, with weights of 0 or more for every direction of the current. A
pair with dry ground between its nodes passes its weights to the four nearest
neighbours.

Sea edge. At the sea nodes on the grid edges, where the water leaves, the load
leaves too: the water one node beyond is clean, c/h = 0, and (2) gives the
loss. A given concentration at the sea is the usual condition of dispersion
models of estuaries (Fischer et al. 1979); 0 is that of an open sea that
mixes the load away. Edges on land and dry or shallow edges stay closed.

The flow and the load are solved as equations of balance, not in passes:
there is no cap. Nothing settles above high water. Where neither quiet water
nor a sea edge is within reach the load goes back to the bed it came from.
The range is multiplied by time_curve. Mass is kept, what leaves is counted.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from .._jit import njit
from ..core.strata import lay_column, mean_fractions_column
from ..numerics import REAL
from .sheet_flow import settling_velocity

MIN_DEPTH = 0.1  # Smallest mean water depth (m), ASSUMED
FILM = 0.001  # Nodes less than this below high water (m) are dry, so that
# rounding does not decide whether a node filled to high water is wet.
# ASSUMED
GRAVITY = 9.81  # m/s2
KA = 1000 * 365.25 * 86400.0  # s
CONVEYANCE = 7.0 / 3.0  # Power of the depth in h U |U|, from eq. 1
SLOWEST = 0.001  # Speed added in quadrature in the friction (m/s), so that
# still water has one. ASSUMED, far below any critical velocity
STEADY = 1.0e-6  # Eq. 1 is solved when the speeds change by this part of them
MOST_FLOWS = 200  # Solutions of eq. 1 with new speeds; the run stops with an
# error if that is not enough
PATIENCE = 10  # Of these without coming closer, then the speeds change by less
ACROSS = 0.6  # K across / (h u*), natural channels (Fischer et al. 1979)
SHEAR = 0.05  # u* / U: a drag coefficient of 0.0025, usual for tidal flow
FINEST = 5.0  # Root of the largest K along / K across. ASSUMED: a limit of
# the grid (pairs of nodes up to 5 apart), not of nature
SOLVED = 1.0e-10  # Largest residual, as a part of the right-hand side
STEPS = 60  # Multigrid steps before the direct solution takes over. Estuaries
# of moderate contrast need up to about 30
CORRECTIONS = 10  # Most solutions for what is left; up to four are needed
PIECE = 8  # Pieces of the grid this small are not cut further
_DX = np.array([1, -1, 0, 0], np.int64)
_DY = np.array([0, 0, 1, -1], np.int64)


def tides_on(d) -> bool:
    return d.range > 0


@dataclass
class TideTotals:
    eroded: float = 0.0  # Volume taken up by the currents (m3)
    lost_each: object = None  # Out over the grid edges (m3, each sediment)


# Priority queue of nodes: lower level first, then lower index

@njit
def _before(la, na, lb, nb):
    return la < lb or (la == lb and na < nb)


@njit
def heap_push(lev, nod, size, level, node):
    k = size
    lev[k] = level
    nod[k] = node
    while k > 0:
        p = (k - 1) // 2
        if not _before(lev[k], nod[k], lev[p], nod[p]):
            break
        lev[k], lev[p] = lev[p], lev[k]
        nod[k], nod[p] = nod[p], nod[k]
        k = p
    return size + 1


@njit
def heap_pop(lev, nod, size):
    """(level, node, new size) of the first item"""
    level, node = lev[0], nod[0]
    size -= 1
    lev[0] = lev[size]
    nod[0] = nod[size]
    k = 0
    while True:
        a = 2 * k + 1
        if a >= size:
            break
        b = a + 1
        c = a
        if b < size and _before(lev[b], nod[b], lev[a], nod[a]):
            c = b
        if not _before(lev[c], nod[c], lev[k], nod[k]):
            break
        lev[k], lev[c] = lev[c], lev[k]
        nod[k], nod[c] = nod[c], nod[k]
        k = c
    return level, node, size


# ---------------------------------------------------------------------------
# Symmetric matrices with rows start[i] to start[i + 1] - 1 of (col, val), the
# diagonal apart

@njit
def _rows(n, ei, ej, ew, ne):
    """The rows of sum over the pairs of w (x_i - x_j): (start, col, val,
    diagonal)"""
    start = np.zeros(n + 1, np.int64)
    for k in range(ne):
        start[ei[k] + 1] += 1
        start[ej[k] + 1] += 1
    for i in range(n):
        start[i + 1] += start[i]
    at = start[:-1].copy()
    col = np.empty(2 * ne, np.int64)
    val = np.empty(2 * ne)
    diag = np.zeros(n)
    for k in range(ne):
        i, j, w = ei[k], ej[k], ew[k]
        col[at[i]], val[at[i]] = j, -w
        at[i] += 1
        col[at[j]], val[at[j]] = i, -w
        at[j] += 1
        diag[i] += w
        diag[j] += w
    return start, col, val, diag


# The solver: conjugate gradients with one multigrid cycle as preconditioner.
# The coarse equations add the rows of nodes joined two by two, twice, along
# their strongest links, and are solved by up to two steps of the same method
# (Notay 2010, Electronic Transactions on Numerical Analysis 37, 123-146;
# Notay and Vassilevski 2008, Numerical Linear Algebra with Applications 15,
# 473-487). The number of steps hardly grows with the grid or with the
# contrast of the weights, as long as that is moderate. The levels lie one
# after the other in the arrays: size[l], node[l] (first row) and link[l]
# (first of col and val) of level l.

COARSEST = 100  # Unknowns solved directly
LEVELS = 40  # More than any grid needs


@njit
def _pairs(n, start, col, val, diag, to):
    """to: the coarse node of each node, joined with its strongest free
    neighbour (-1: not needed there, its diagonal rules or it is not an
    unknown); returns their number"""
    to[:] = -2
    nc = 0
    for i in range(n):
        off = 0.0
        for k in range(start[i], start[i + 1]):
            off -= val[k]
        if not diag[i] > 0 or diag[i] >= 5.0 * off:
            to[i] = -1
    for i in range(n):
        if to[i] != -2:
            continue
        best = -1
        most = 0.0
        strongest = 0.0
        for k in range(start[i], start[i + 1]):
            j = col[k]
            if j == i or to[j] == -1:
                continue
            strongest = max(strongest, -val[k])
            if to[j] == -2 and -val[k] > most:
                most = -val[k]
                best = j
        to[i] = nc
        if best >= 0 and most >= 0.25 * strongest:
            to[best] = nc
        nc += 1
    return nc


@njit
def _coarse(n, start, col, val, diag, to, nc):
    """The rows added up over the coarse nodes"""
    count = np.zeros(nc + 1, np.int64)
    for i in range(n):
        if to[i] >= 0:
            count[to[i] + 1] += 1
    for c in range(nc):
        count[c + 1] += count[c]
    members = np.empty(count[nc], np.int64)
    at = count[:-1].copy()
    for i in range(n):
        if to[i] >= 0:
            members[at[to[i]]] = i
            at[to[i]] += 1
    cstart = np.zeros(nc + 1, np.int64)
    ccol = np.empty(start[n], np.int64)
    cval = np.empty(start[n])
    cdiag = np.zeros(nc)
    where = np.full(nc, -1, np.int64)
    m = 0
    for c in range(nc):
        first = m
        for q in range(count[c], count[c + 1]):
            i = members[q]
            cdiag[c] += diag[i]
            for k in range(start[i], start[i + 1]):
                t = to[col[k]]
                if t < 0:
                    continue
                if t == c:
                    cdiag[c] += val[k]
                elif where[t] < first:
                    where[t] = m
                    ccol[m], cval[m] = t, val[k]
                    m += 1
                else:
                    cval[where[t]] += val[k]
        cstart[c + 1] = m
    return cstart, ccol[:m].copy(), cval[:m].copy(), cdiag


@njit
def _levels(start, col, val, diag):
    """The multigrid levels in one set of arrays, and the Cholesky factor of
    the coarsest"""
    n = diag.size
    size = np.zeros(LEVELS, np.int64)
    node = np.zeros(LEVELS + 1, np.int64)
    link = np.zeros(LEVELS + 1, np.int64)
    starts, cols, vals, diags = [start], [col], [val], [diag]
    tos = [np.full(n, -1, np.int64)]
    size[0] = n
    last = 0
    while size[last] > COARSEST and last < LEVELS - 1:
        m = size[last]
        to = np.empty(m, np.int64)
        nc = _pairs(m, starts[last], cols[last], vals[last], diags[last], to)
        a, b, c, d = _coarse(m, starts[last], cols[last], vals[last],
                             diags[last], to, nc)
        to2 = np.empty(nc, np.int64)
        nc2 = _pairs(nc, a, b, c, d, to2)
        if nc2 == 0 or nc2 > 0.9 * m:
            break
        a2, b2, c2, d2 = _coarse(nc, a, b, c, d, to2, nc2)
        for i in range(m):
            if to[i] >= 0:
                to[i] = to2[to[i]]
        tos[last] = to
        starts.append(a2)
        cols.append(b2)
        vals.append(c2)
        diags.append(d2)
        tos.append(np.full(nc2, -1, np.int64))
        last += 1
        size[last] = nc2
    for k in range(last + 1):
        node[k + 1] = node[k] + size[k]
        link[k + 1] = link[k] + starts[k][size[k]]
    st = np.empty(node[last + 1] + last + 1, np.int64)
    co = np.empty(link[last + 1], np.int64)
    va = np.empty(link[last + 1])
    di = np.empty(node[last + 1])
    to = np.empty(node[last + 1], np.int64)
    for k in range(last + 1):
        st[node[k] + k:node[k + 1] + k + 1] = starts[k][:size[k] + 1] + link[k]
        co[link[k]:link[k + 1]] = cols[k][:link[k + 1] - link[k]]
        va[link[k]:link[k + 1]] = vals[k][:link[k + 1] - link[k]]
        di[node[k]:node[k + 1]] = diags[k]
        to[node[k]:node[k + 1]] = tos[k]
    # The coarsest: a full matrix if it is small, else only smoothed
    m = size[last] if size[last] <= COARSEST else 0
    low = np.zeros((m, m))
    for i in range(m):
        low[i, i] = di[node[last] + i] if di[node[last] + i] > 0 else 1.0
        for k in range(st[node[last] + last + i],
                       st[node[last] + last + i + 1]):
            if di[node[last] + i] > 0 and di[node[last] + co[k]] > 0:
                low[i, co[k]] += va[k]
    for j in range(m):
        t = low[j, j]
        for k in range(j):
            t -= low[j, k] * low[j, k]
        # A pivot lost to rounding: that unknown is left to the smoothing
        root = math.sqrt(t) if t > 1e-14 * low[j, j] else 0.0
        low[j, j] = root
        for i in range(j + 1, m):
            t = low[i, j]
            for k in range(j):
                t -= low[i, k] * low[j, k]
            low[i, j] = t / root if root > 0 else 0.0
    return last, size, node, st, co, va, di, to, low


@njit
def _apply(n, st, co, va, di, x, out):
    """out = A x on one level; rows without a diagonal are not unknowns"""
    for i in range(n):
        t = 0.0
        if di[i] > 0:
            t = di[i] * x[i]
            for k in range(st[i], st[i + 1]):
                t += va[k] * x[co[k]]
        out[i] = t


@njit
def _smooth(n, st, co, va, di, b, x, up):
    """One Gauss-Seidel sweep, upwards or downwards"""
    for q in range(n):
        i = q if up else n - 1 - q
        if di[i] > 0:
            t = b[i]
            for k in range(st[i], st[i + 1]):
                t -= va[k] * x[co[k]]
            x[i] = t / di[i]


@njit
def _coarsest(n, low, d, r, z):
    """z of low low^T z = r"""
    for i in range(n):
        t = r[i]
        for k in range(i):
            t -= low[i, k] * z[k]
        z[i] = t / low[i, i] if low[i, i] > 0 and d[i] > 0 else 0.0
    for i in range(n - 1, -1, -1):
        t = z[i]
        for k in range(i + 1, n):
            t -= low[k, i] * z[k]
        z[i] = t / low[i, i] if low[i, i] > 0 and d[i] > 0 else 0.0


@njit
def _cycle(last, size, node, st, co, va, di, to, low, w):
    """One multigrid cycle: w[1], about A^-1 w[0] on the finest level. On
    each level smoothing, up to two steps of flexible conjugate gradients on
    the coarse equations (each a cycle there) and smoothing again. w: six
    arrays over all levels, the right-hand side, the result, and x, p, A p
    and a spare one of those steps. (Written without recursion, which code
    that numba keeps on disk does not allow.)"""
    r, z, x, p, ap, q = w[0], w[1], w[2], w[3], w[4], w[5]
    came = np.zeros(last + 1, np.int64)  # Results of the coarser level
    rho = np.zeros(last + 1)
    k = 0
    while k >= 0:
        n = size[k]
        a, b = node[k], node[k + 1]
        s = st[a + k:b + k + 1]
        d = di[a:b]
        if came[k] == 0:
            if k == last and low.shape[0] == n:
                _coarsest(n, low, d, r[a:b], z[a:b])
            else:
                z[a:b] = 0.0
                _smooth(n, s, co, va, d, r[a:b], z[a:b], True)
                if k < last:
                    _apply(n, s, co, va, d, z[a:b], q[a:b])
                    c = node[k + 2]
                    r[b:c] = 0.0
                    x[b:c] = 0.0
                    for i in range(n):
                        if to[a + i] >= 0:
                            r[b + to[a + i]] += r[a + i] - q[a + i]
                    k += 1
                    came[k] = 0
                    continue
                _smooth(n, s, co, va, d, r[a:b], z[a:b], False)
        else:
            m = size[k + 1]
            c = node[k + 2]
            cs = st[b + k + 1:c + k + 2]
            cd = di[b:c]
            zc = z[b:c]
            if k + 1 == last:
                x[b:c] = zc
            elif came[k] == 1:
                p[b:c] = zc
                _apply(m, cs, co, va, cd, p[b:c], ap[b:c])
                rho[k] = (p[b:c] * ap[b:c]).sum()
                if rho[k] > 0:
                    alpha = (p[b:c] * r[b:c]).sum() / rho[k]
                    before = (r[b:c] * r[b:c]).sum()
                    r[b:c] -= alpha * ap[b:c]
                    x[b:c] += alpha * p[b:c]
                    if (r[b:c] * r[b:c]).sum() > 0.0625 * before:
                        k += 1
                        came[k] = 0
                        continue
            else:
                q[b:c] = zc - ((zc * ap[b:c]).sum() / rho[k]) * p[b:c]
                _apply(m, cs, co, va, cd, q[b:c], p[b:c])
                rho2 = (q[b:c] * p[b:c]).sum()
                if rho2 > 0:
                    x[b:c] += ((q[b:c] * r[b:c]).sum() / rho2) * q[b:c]
            for i in range(n):
                if to[a + i] >= 0:
                    z[a + i] += x[b + to[a + i]]
            _smooth(n, s, co, va, d, r[a:b], z[a:b], False)
        k -= 1
        if k >= 0:
            came[k] += 1


# The direct solution, for what the multigrid cycles do not solve: nearly dry
# ground beside deep water, where the weights of neighbours differ by 1e10 and
# more. The nodes are numbered by nested dissection: a line of nodes that cuts
# the piece in two comes last, then each half is cut again (George 1973, SIAM
# Journal on Numerical Analysis 10, 345-363); the lines are levels of
# neighbours counted from a far end (George and Liu 1978, same journal 15,
# 1053-1069). The nodes are then eliminated in that order. Each row is kept as
# its pairs w (x_i - x_j) and its leak s x_i, never as their sum. Eliminating
# node v adds w_iv w_vj / d to the pair i, j and w_iv s_v / d to the leak of i,
# d = s_v + sum w_vj. Nothing is subtracted, so no digits are lost, whatever
# the contrast (Grassmann, Taksar and Heyman 1985, Operations Research 33,
# 1107-1116; for a leak: Alfa, Xue and Ye 2002, Mathematics of Computation 71,
# 217-236).

@njit
def _levels_from(first, start, col, mark, name, seen, tag, queue):
    """The nodes of piece name joined to first, in the order of their distance
    in pairs, in queue; returns their number, the number of levels and where
    the last level begins. seen: tag where reached"""
    queue[0] = first
    seen[first] = tag
    size = 1
    levels = 0
    begin = 0
    while True:
        end = size
        for q in range(begin, end):
            i = queue[q]
            for k in range(start[i], start[i + 1]):
                j = col[k]
                if mark[j] == name and seen[j] != tag:
                    seen[j] = tag
                    queue[size] = j
                    size += 1
        levels += 1
        if size == end:
            return size, levels, begin
        begin = end


@njit
def _dissect(start, col, diag):
    """The unknowns (diagonal over 0) in the order of elimination"""
    n = diag.size
    order = np.empty(n, np.int64)
    m = 0
    mark = np.full(n, -1, np.int64)
    for i in range(n):
        if diag[i] > 0:
            order[m] = i
            mark[i] = 0
            m += 1
    order = order[:m]
    seen = np.full(n, -1, np.int64)
    queue = np.empty(n, np.int64)
    far = np.empty(n, np.int64)
    todo = [(0, m)]
    name = 0
    tag = 0
    while len(todo) > 0:
        lo, hi = todo.pop()
        if hi - lo <= PIECE:
            continue
        name += 1
        for q in range(lo, hi):
            mark[order[q]] = name
        size, levels, last = _levels_from(order[lo], start, col, mark, name,
                                          seen, tag, queue)
        tag += 1
        if size < hi - lo:  # Two pieces that are not joined
            k = lo + size
            for q in range(lo, hi):
                if seen[order[q]] != tag - 1:
                    far[k - lo] = order[q]
                    k += 1
            order[lo:lo + size] = queue[:size]
            order[lo + size:hi] = far[size:hi - lo]
            todo.append((lo, lo + size))
            todo.append((lo + size, hi))
            continue
        while True:  # From a far end there are more and shorter levels
            size, more, last = _levels_from(queue[last], start, col, mark,
                                            name, seen, tag, queue)
            tag += 1
            if more <= levels:
                break
            levels = more
        if more < 3:
            continue
        # The shortest level that leaves at least a third on each side, else
        # the one in the middle
        for i in range(size):
            far[queue[i]] = -1
        far[queue[0]] = 0
        for q in range(size):
            i = queue[q]
            for k in range(start[i], start[i + 1]):
                j = col[k]
                if mark[j] == name and far[j] < 0:
                    far[j] = far[i] + 1
        cut = -1
        middle = -1
        width = size
        q = 0
        while q < size:
            e = q
            while e < size and far[queue[e]] == far[queue[q]]:
                e += 1
            if 3 * q >= size and 3 * (size - e) >= size and e - q < width:
                cut = far[queue[q]]
                width = e - q
            if 2 * e >= size and middle < 0:
                middle = min(max(far[queue[q]], 1), more - 2)
            q = e
        if cut < 0:
            cut = middle
        a, c = lo, hi
        for q in range(size):  # Before the cut, then behind it, then the cut
            i = queue[q]
            if far[i] < cut:
                order[a] = i
                a += 1
        b = a
        for q in range(size):
            i = queue[q]
            if far[i] > cut:
                order[b] = i
                b += 1
        c = b
        for q in range(size):
            i = queue[q]
            if far[i] == cut:
                order[c] = i
                c += 1
        todo.append((lo, a))
        todo.append((a, b))
    return order


@njit
def _eliminate(start, col, val, sink, order):
    """The elimination: (first, row, weight, d), in column v the pairs of the
    node order[v] with the later ones when it is eliminated, and d"""
    n = sink.size
    m = order.size
    place = np.full(n, -1, np.int64)
    for v in range(m):
        place[order[v]] = v
    # Which pairs there will be: those of the node and those it takes over
    # from the nodes that have it as their first later neighbour
    first = np.zeros(m + 1, np.int64)
    row = np.empty(8 * m + 64, np.int64)
    child = np.full(m, -1, np.int64)
    brother = np.full(m, -1, np.int64)
    seen = np.full(m, -1, np.int64)
    size = 0
    for v in range(m):
        if size + m > row.size:
            more = np.empty(2 * row.size + m, np.int64)
            more[:size] = row[:size]
            row = more
        begin = size
        seen[v] = v
        i = order[v]
        for k in range(start[i], start[i + 1]):
            u = place[col[k]]
            if u > v and seen[u] != v:
                seen[u] = v
                row[size] = u
                size += 1
        c = child[v]
        while c >= 0:
            for q in range(first[c], first[c + 1]):
                u = row[q]
                if seen[u] != v:
                    seen[u] = v
                    row[size] = u
                    size += 1
            c = brother[c]
        first[v + 1] = size
        if size > begin:
            row[begin:size].sort()
            brother[v] = child[row[begin]]
            child[row[begin]] = v
    row = row[:size].copy()
    # The numbers, column by column
    weight = np.empty(size)
    d = np.empty(m)
    leak = np.empty(m)
    full = np.zeros(m)
    at = first[:-1].copy()  # The next pair of each column still to be used
    head = np.full(m, -1, np.int64)  # The columns that have v as next pair
    after = np.full(m, -1, np.int64)
    for v in range(m):
        i = order[v]
        s = sink[i]
        for k in range(start[i], start[i + 1]):
            u = place[col[k]]
            if u > v:
                full[u] -= val[k]
        c = head[v]
        while c >= 0:
            then = after[c]
            q = at[c]
            f = weight[q] / d[c]
            s += f * leak[c]
            for k in range(q + 1, first[c + 1]):
                full[row[k]] += f * weight[k]
            at[c] = q + 1
            if q + 1 < first[c + 1]:
                u = row[q + 1]
                after[c] = head[u]
                head[u] = c
            c = then
        leak[v] = s
        for q in range(first[v], first[v + 1]):
            weight[q] = full[row[q]]
            full[row[q]] = 0.0
            s += weight[q]
        d[v] = s
        if first[v + 1] > first[v]:
            u = row[first[v]]
            after[v] = head[u]
            head[u] = v
    return first, row, weight, d


@njit
def _direct(start, col, val, diag, sink, b, x, flow, goal):
    """The solution x by elimination and the flow w (x_i - x_j) of each entry
    of the rows. In a pool behind nearly dry ground the slope of the water can
    lie below the last digit of its level, so the flow is not taken from x:
    it is the sum of the flows of the first solution and of its corrections,
    each solved for what the flows so far leave in the balance of the nodes
    (iterative refinement: Higham 2002, Accuracy and Stability of Numerical
    Algorithms, chapter 12), until that is within goal. Returns whether it
    was reached."""
    n = b.size
    order = _dissect(start, col, diag)
    first, row, weight, d = _eliminate(start, col, val, sink, order)
    m = order.size
    y = np.empty(m)
    e = np.zeros(n)
    away = np.zeros(n)
    r = np.where(diag > 0, b, 0.0)
    x[:] = 0.0
    flow[:] = 0.0
    for _ in range(CORRECTIONS):
        for v in range(m):
            y[v] = r[order[v]]
        for v in range(m):
            y[v] /= d[v]
            for q in range(first[v], first[v + 1]):
                y[row[q]] += weight[q] * y[v]
        for v in range(m - 1, -1, -1):
            for q in range(first[v], first[v + 1]):
                y[v] += weight[q] / d[v] * y[row[q]]
        for v in range(m):
            e[order[v]] = y[v]
            x[order[v]] += y[v]
        left = 0.0
        for i in range(n):
            if diag[i] > 0:
                away[i] += sink[i] * e[i]
                t = b[i] - away[i]
                for k in range(start[i], start[i + 1]):
                    flow[k] -= val[k] * (e[i] - e[col[k]])
                    t -= flow[k]
                r[i] = t
                left += abs(t)
        if left <= goal:
            return True
    return False


@njit
def _solve(start, col, val, diag, sink, b, x, flow, direct):
    """Solve A x = b until the sum of the residuals is SOLVED of that of b.
    A: the pairs, val < 0, and the leak sink of each row; diag is the sum of
    both. Rows with diagonal 0 are no unknowns: x is 0 there. First STEPS
    steps of conjugate gradients from the first guess x, unless direct; then
    the direct solution. Returns 0 if it is not solved, 1 if solved by the
    steps, 2 if directly: then flow has the flow w (x_i - x_j) of each entry
    of the rows."""
    n = b.size
    goal = 0.0
    for i in range(n):
        if diag[i] > 0:
            goal += abs(b[i])
        else:
            x[i] = 0.0
    goal *= SOLVED
    if direct:
        return 2 if _direct(start, col, val, diag, sink, b, x, flow,
                            goal) else 0
    r = np.empty(n)
    ap = np.empty(n)
    _apply(n, start, col, val, diag, x, r)
    size0 = 0.0
    for i in range(n):
        r[i] = b[i] - r[i] if diag[i] > 0 else 0.0
        size0 += abs(r[i])
    if size0 <= goal:
        return 1
    last, size, node, st, co, va, di, to, low = _levels(start, col, val, diag)
    w = np.zeros((6, di.size))
    z = w[1, :n]
    p = np.zeros(n)
    rho = 0.0
    for count in range(STEPS):
        w[0, :n] = r
        _cycle(last, size, node, st, co, va, di, to, low, w)
        if rho > 0:
            z -= ((z * ap).sum() / rho) * p
        p[:] = z
        _apply(n, start, col, val, diag, p, ap)
        rho = (p * ap).sum()
        if not rho > 0:
            break
        alpha = (p * r).sum() / rho
        x += alpha * p
        r -= alpha * ap
        left = np.abs(r).sum()
        if left <= goal or count % 20 == 19:
            # The residual itself, free of drift
            _apply(n, start, col, val, diag, x, r)
            for i in range(n):
                r[i] = b[i] - r[i] if diag[i] > 0 else 0.0
            left = np.abs(r).sum()
            if left <= goal:
                return 1
            rho = 0.0
    return 2 if _direct(start, col, val, diag, sink, b, x, flow, goal) else 0


# ---------------------------------------------------------------------------
# Water

@njit
def _sea_nodes(z, nx, ny, hw, openz):
    """Whether each node is sea: the deep wet edge nodes, else the wet edge
    nodes, else the deep nodes"""
    n = z.size
    sea = np.zeros(n, np.bool_)
    for rule in range(3):
        found = False
        for i in range(n):
            ix, iy = i % nx, i // nx
            edge = ix == 0 or iy == 0 or ix == nx - 1 or iy == ny - 1
            if z[i] < hw and (edge or rule == 2) and \
                    (z[i] < openz or rule == 1):
                sea[i] = True
                found = True
        if found:
            break
    return sea


@njit
def _reached(z, sea, nx, ny, hw, dx, dy):
    """Whether each node is wet and joined to the sea by wet nodes"""
    n = z.size
    joined = sea.copy()
    todo = np.empty(n, np.int64)
    size = 0
    for i in range(n):
        if sea[i]:
            todo[size] = i
            size += 1
    while size > 0:
        size -= 1
        i = todo[size]
        ix, iy = i % nx, i // nx
        for d in range(4):
            jx, jy = ix + dx[d], iy + dy[d]
            if jx < 0 or jx >= nx or jy < 0 or jy >= ny:
                continue
            j = jy * nx + jx
            if not joined[j] and z[j] < hw:
                joined[j] = True
                todo[size] = j
                size += 1
    return joined


@njit
def _flow(wet, sea, depth, source, nx, ny):
    """Eq. 1: the flow over each node, qx and qy, in the unit of source (added
    at each node) per cell side, and whether it was solved. The conveyance
    depends on the speed: solved again with the mean (geometric) of the old
    and the new speed until the speeds stay; nearer to the old one if they do
    not come closer to it."""
    n = wet.size
    ei = np.empty(2 * n, np.int64)
    ej = np.empty(2 * n, np.int64)
    ew = np.empty(2 * n)
    side = np.empty(2 * n, np.bool_)
    ne = 0
    for d in range(2):
        for i in range(n):
            if not wet[i]:
                continue
            ix, iy = i % nx, i // nx
            if (ix if d == 0 else iy) + 1 >= (nx if d == 0 else ny):
                continue
            j = i + (1 if d == 0 else nx)
            if wet[j] and not (sea[i] and sea[j]):
                ei[ne], ej[ne] = i, j
                side[ne] = sea[i] or sea[j]
                ne += 1
    # The pairs without a sea node first; the water level of the sea is 0
    order = np.empty(ne, np.int64)
    m = 0
    for e in range(ne):
        if not side[e]:
            order[m] = e
            m += 1
    k = m
    for e in range(ne):
        if side[e]:
            order[k] = e
            k += 1
    ei, ej = ei[order], ej[order]
    level = np.zeros(n)
    rhs = np.zeros(n)
    total = 0.0
    for i in range(n):
        if wet[i] and not sea[i]:
            rhs[i] = source[i]
            total += source[i]
    qx = np.zeros(n)
    qy = np.zeros(n)
    if not total > 0:
        return qx, qy, True
    speed = np.ones(n)
    k = np.zeros(n)
    way = 1
    share = 0.5
    least = np.inf
    since = 0
    for count in range(MOST_FLOWS):
        most = 0.0
        for i in range(n):
            if wet[i]:
                k[i] = depth[i] ** CONVEYANCE / speed[i]
                most = max(most, k[i])
        for e in range(ne):
            a, b = ei[e], ej[e]
            ew[e] = 2.0 * k[a] * k[b] / (k[a] + k[b]) / most
        start, col, val, diag = _rows(n, ei, ej, ew, m)
        sink = np.zeros(n)
        for e in range(m, ne):
            i = ej[e] if sea[ei[e]] else ei[e]
            diag[i] += ew[e]
            sink[i] += ew[e]
        flow = np.empty(val.size)
        way = _solve(start, col, val, diag, sink, rhs, level, flow, way == 2)
        if way == 0:
            return qx, qy, False
        qx[:] = 0.0
        qy[:] = 0.0
        if way == 2:  # The flow of the direct solution
            for a in range(n):
                for e in range(start[a], start[a + 1]):
                    b = col[e]
                    if b == a + 1:
                        qx[a] += 0.5 * flow[e]
                        qx[b] += 0.5 * flow[e]
                    elif b > a:
                        qy[a] += 0.5 * flow[e]
                        qy[b] += 0.5 * flow[e]
        for e in range(m if way == 2 else 0, ne):
            a, b = ei[e], ej[e]
            q = 0.5 * ew[e] * (level[a] - level[b])
            if b == a + 1:
                qx[a] += q
                qx[b] += q
            else:
                qy[a] += q
                qy[b] += q
        for i in range(n):  # The flow goes on over the grid edge
            if sea[i]:
                ix, iy = i % nx, i // nx
                if ix == 0 or ix == nx - 1:
                    qx[i] *= 2.0
                if iy == 0 or iy == ny - 1:
                    qy[i] *= 2.0
        change = 0.0
        size = 0.0
        for i in range(n):
            if wet[i]:
                u = math.sqrt(qx[i] * qx[i] + qy[i] * qy[i]) / depth[i]
                u = math.sqrt(u * u + SLOWEST * SLOWEST)
                if count > 0:
                    change += abs(u - speed[i]) * depth[i]
                    if share == 0.5:
                        u = math.sqrt(u * speed[i])
                    else:
                        u = speed[i] * (u / speed[i]) ** share
                size += u * depth[i]
                speed[i] = u
        if count > 0 and change <= STEADY * size:
            return qx, qy, True
        if count > 0:  # Speeds that swing between two states: smaller steps
            if change < 0.9 * least:
                least = change
                since = 0
            else:
                since += 1
            if since == PATIENCE:
                share *= 0.5
                since = 0
    return qx, qy, False


# ---------------------------------------------------------------------------
# Load

@njit
def _selling(a, b, c, vx, vy, w):
    """Selling's decomposition of the tensor [[a, b], [b, c]]: three offsets
    v (whole numbers) and weights w >= 0 with the tensor = sum w v v^T"""
    x = np.array([1, 0, -1], np.int64)
    y = np.array([0, 1, -1], np.int64)
    small = -1e-12 * (a + c)
    for _ in range(100):
        worst = 0.0
        at = -1
        for m in range(3):
            p, q = (m + 1) % 3, (m + 2) % 3
            dot = x[p] * (a * x[q] + b * y[q]) + y[p] * (b * x[q] + c * y[q])
            w[m] = -dot
            vx[m], vy[m] = -y[m], x[m]
            if dot > -small and dot > worst:
                worst = dot
                at = m
        if at < 0:
            break
        p, q = (at + 1) % 3, (at + 2) % 3
        x[at], y[at] = x[p] - x[q], y[p] - y[q]
        x[p], y[p] = -x[p], -y[p]
    for m in range(3):
        if not w[m] > 0:
            w[m] = 0.0


@njit
def _joined(wet, nx, ny, ix, iy, vx, vy):
    """Whether the node at (vx, vy) from (ix, iy) lies in the grid with only
    wet nodes in the rectangle of the two"""
    jx, jy = ix + vx, iy + vy
    if jx < 0 or jx >= nx or jy < 0 or jy >= ny:
        return False
    for y in range(min(iy, jy), max(iy, jy) + 1):
        for x in range(min(ix, jx), max(ix, jx) + 1):
            if not wet[y * nx + x]:
                return False
    return True


@njit
def _spreading(wet, depth, ux, uy, half, cs, excursion, tides, sea, nx, ny):
    """The rows of -(T/2) div(h K grad) of eq. 2 on c/h. tides: half periods
    in the step. Two nodes that exchange less than their water in all of them
    are not joined: no balance is reached between them. Last, the outlet of
    each node: what a concentration c/h of 1 sends over the grid edges, not
    0 only at sea nodes on them. The water one node beyond is clean and has
    the current of the edge node."""
    n = wet.size
    ei = np.empty(12 * n, np.int64)
    ej = np.empty(12 * n, np.int64)
    ew = np.empty(12 * n)
    ne = 0
    outlet = np.zeros(n)
    vx = np.empty(3, np.int64)
    vy = np.empty(3, np.int64)
    w = np.empty(3)
    for i in range(n):
        if not wet[i]:
            continue
        u = math.sqrt(ux[i] * ux[i] + uy[i] * uy[i])
        if not u > 0:
            continue
        h = depth[i]
        far = u * half
        if excursion > 0 and far > excursion:
            far = excursion
        along = far * far / half
        across = max(ACROSS * h * SHEAR * u, along / (FINEST * FINEST))
        along = max(along, across)
        s = 0.5 * h * half / (cs * cs)
        cx, cy = ux[i] / u, uy[i] / u
        more = along - across
        _selling(s * (across + more * cx * cx), s * more * cx * cy,
                 s * (across + more * cy * cy), vx, vy, w)
        ix, iy = i % nx, i // nx
        for m in range(3):
            if not w[m] > 0:
                continue
            for sign in (1, -1):
                ax, ay = sign * vx[m], sign * vy[m]
                if _joined(wet, nx, ny, ix, iy, ax, ay):
                    j = i + ay * nx + ax
                    if w[m] * tides < min(h, depth[j]):
                        continue
                    ei[ne], ej[ne] = i, i + ay * nx + ax
                    ew[ne] = w[m]
                    ne += 1
                else:  # Dry ground or the grid edge: along the axes
                    for q in range(2):
                        if (ax if q == 0 else ay) == 0:
                            continue
                        tx = (1 if ax > 0 else -1) if q == 0 else 0
                        ty = (1 if ay > 0 else -1) if q == 1 else 0
                        more = w[m] * (ax * ax if q == 0 else ay * ay)
                        if _joined(wet, nx, ny, ix, iy, tx, ty):
                            j = i + ty * nx + tx
                            if more * tides < min(h, depth[j]):
                                continue
                            ei[ne], ej[ne] = i, j
                            ew[ne] = more
                            ne += 1
                        elif sea[i] and not (0 <= ix + tx < nx and
                                             0 <= iy + ty < ny) and \
                                2.0 * more * tides >= h:
                            outlet[i] += 2.0 * more
    start, col, val, diag = _rows(n, ei, ej, ew, ne)
    return start, col, val, diag, outlet


@njit
def _quiet_reach(start, col, sink, group, todo):
    """group: number of the set of nodes joined by the load's paths, for each
    node; returns whether each set has a sink"""
    n = sink.size
    group[:] = -1
    has = np.zeros(n, np.bool_)
    ng = 0
    for i0 in range(n):
        if group[i0] >= 0:
            continue
        group[i0] = ng
        todo[0] = i0
        size = 1
        while size > 0:
            size -= 1
            i = todo[size]
            if sink[i] > 0:
                has[ng] = True
            for k in range(start[i], start[i + 1]):
                j = col[k]
                if group[j] < 0:
                    group[j] = ng
                    todo[size] = j
                    size += 1
        ng += 1
    return has


@njit
def _settle(start, col, val, diag, outlet, depth, part, load, room, laid):
    """Eq. 2 for one sediment: laid (m) of load (m), part S of each node,
    at most room (m). Nodes that fill up take their room and pass the rest
    on, so the others get more: the full nodes only grow in number. Returns
    what left over the grid edges (m, the sum) and whether all was solved."""
    n = load.size
    conc = np.zeros(n)
    sink = np.empty(n)
    rhs = np.empty(n)
    d = np.empty(n)
    full = np.zeros(n, np.bool_)
    group = np.empty(n, np.int64)
    todo = np.empty(n, np.int64)
    flow = np.empty(val.size)
    way = 1
    good = True
    for i in range(n):
        if not room[i] > 0:
            full[i] = True
    while True:
        for i in range(n):
            sink[i] = 0.0 if full[i] else part[i] * depth[i]
            sink[i] += outlet[i]
            d[i] = diag[i] + sink[i]
            rhs[i] = load[i]
            if full[i] and room[i] > 0:
                rhs[i] -= room[i]
        has = _quiet_reach(start, col, sink, group, todo)
        for i in range(n):  # No quiet water or sea edge in reach: stays
            if not has[group[i]]:
                d[i] = 0.0
                conc[i] = 0.0
        way = _solve(start, col, val, d, sink, rhs, conc, flow, way == 2)
        good = way > 0 and good
        more = False
        for i in range(n):
            if full[i]:
                laid[i] = room[i] if room[i] > 0 else 0.0
                continue
            laid[i] = max(part[i] * depth[i] * conc[i], 0.0)
            if laid[i] > room[i]:
                full[i] = True
                more = True
        if not more:
            break
    # What nothing takes goes back to the bed it came from, and the rounding
    # of the solution over all that was laid
    ng = has.size
    given = np.zeros(ng)
    took = np.zeros(ng)
    away = np.zeros(ng)
    for i in range(n):
        given[group[i]] += load[i]
        gone = max(outlet[i] * conc[i], 0.0)
        away[group[i]] += gone
        took[group[i]] += laid[i] + gone
    for i in range(n):
        g = group[i]
        if has[g]:
            if took[g] > 0:
                laid[i] *= given[g] / took[g]
        elif given[g] > 0:
            laid[i] += max(given[g] - took[g], 0.0) * load[i] / given[g]
    left = 0.0
    for g in range(ng):
        if has[g] and took[g] > 0:
            left += away[g] * given[g] / took[g]
    return left, good


@njit
def _slab(part, want, cover):
    """Thickness of the slab of mixture part (parts of each sediment) that is
    worked over when at most want (m) of each is taken from it and the rest
    stays as a cover (m) on what lies below"""
    nsed = part.size
    done = np.zeros(nsed, np.bool_)
    stays = 1.0
    gone = 0.0
    for s in range(nsed):
        if want[s] > 0:
            stays -= part[s]
        else:
            done[s] = True
    while True:
        first = -1
        least = np.inf
        for s in range(nsed):
            if not done[s] and part[s] > 0 and want[s] / part[s] < least:
                least = want[s] / part[s]
                first = s
        if first < 0 or (stays > 1e-12 and
                         (cover + gone) / stays <= least):
            return (cover + gone) / max(stays, 1e-12)
        done[first] = True
        stays += part[first]
        gone += want[first]


@njit
def _dig(lay, count, rock, want, deepest, mixing, taken, lag):
    """Take up to want (m) of each sediment from the top of the column down,
    none once the bed is lower by deepest (m, per sediment) or lies under
    mixing (m) of what stayed behind. taken: what was taken (m); returns its
    sum."""
    nsed = want.size
    part = np.empty(nsed)
    ask = np.empty(nsed)
    taken[:] = 0.0
    lost = 0.0
    cover = np.float64(mixing)  # Still to come until the bed is armoured
    for j in range(count - 1, -2, -1):
        most = 0.0
        thick = 0.0
        for s in range(nsed):
            part[s] = lay[j, s] if j >= 0 else rock[s]
            thick += part[s]
        if not thick > 0:
            continue
        for s in range(nsed):
            part[s] /= thick
            ask[s] = max(min(want[s] - taken[s], deepest[s] - lost), 0.0)
            most = max(most, ask[s] * part[s])
        if j < 0 and not most > 0:
            break
        slab = _slab(part, ask, cover)
        whole = j >= 0 and slab >= thick
        if whole:
            slab = thick
        for s in range(nsed):
            got = min(ask[s], slab * part[s])
            if j >= 0:
                got = min(got, np.float64(lay[j, s]))
                lay[j, s] = REAL(lay[j, s] - got)
            else:
                lag[s] = REAL(max(slab * part[s] - got, 0.0))
            taken[s] += got
            lost += got
            cover -= slab * part[s] - got
        if j < 0:
            lay_column(lay, count, lag)
        if not whole or not cover > 0:
            break
    return lost


@njit
def _tides(top, store, count, rock, cs, duration, sealevel, rng, factor,
           ucrit_sed, ws_sed, period, open_depth, excursion, mixing, velocity,
           lost_each, dx, dy):
    """One step; returns (volume eroded, whether all was solved) and adds to
    lost_each the volume of each sediment that left over the grid edges"""
    nx, ny = top.shape
    n = nx * ny
    nsed = store.shape[2]
    flat = np.empty(n)
    for i in range(n):
        flat[i] = top[i % nx, i // nx]
    hw = sealevel + 0.5 * rng
    lw = sealevel - 0.5 * rng
    area = cs * cs
    half = np.float64(period) * 3600.0 / 2.0  # Half period (s)

    sea = _sea_nodes(flat, nx, ny, hw - FILM, sealevel - open_depth)
    wet = _reached(flat, sea, nx, ny, hw - FILM, dx, dy)
    # Mean water depth over the tide, and the prism as a flow (m2/s per cell
    # side)
    depth = np.zeros(n)
    source = np.zeros(n)
    for i in range(n):
        if wet[i]:
            z = flat[i]
            h = 0.5 * (hw - max(z, lw)) + max(lw - z, 0.0)
            depth[i] = max(h, MIN_DEPTH)
            source[i] = (hw - max(z, lw)) * cs / half
    ux, uy, good = _flow(wet, sea, depth, source, nx, ny)
    vel = np.zeros(n)
    for i in range(n):
        if wet[i]:
            ux[i] /= depth[i]
            uy[i] /= depth[i]
            u = math.sqrt(ux[i] * ux[i] + uy[i] * uy[i])
            most = math.sqrt(GRAVITY * depth[i]) / (math.pi / 2)
            if u > most:
                ux[i] *= most / u
                uy[i] *= most / u
                u = most
            vel[i] = math.pi / 2 * u
        velocity[i % nx, i // nx] = vel[i]

    # Erosion where the current is above the critical velocity, down to the
    # depth at which the flow would just reach it
    load = np.zeros((nsed, n))
    want = np.zeros(nsed)
    deepest = np.zeros(nsed)
    frac = np.zeros(nsed)
    taken = np.zeros(nsed)
    lag = np.zeros(nsed, REAL)
    eroded = 0.0
    for i in range(n):
        u = vel[i]
        if not u > 0:
            continue
        mean_fractions_column(store[i], count, rock[i], mixing, frac)
        total = 0.0
        for s in range(nsed):
            want[s] = 0.0
            deepest[s] = 0.0
            uc = np.float64(ucrit_sed[s])
            if u > uc:
                want[s] = max(factor * frac[s] * (u * u / (uc * uc) - 1.0) *
                              duration, 0.0)
                deepest[s] = depth[i] * (u / uc - 1.0)
                total += want[s]
        if not total > 0:
            continue
        lost = _dig(store[i], count, rock[i], want, deepest, mixing, taken,
                    lag)
        for s in range(nsed):
            load[s, i] = taken[s]
        if lost > 0:
            flat[i] -= lost
            top[i % nx, i // nx] = flat[i]
            eroded += lost * area
    if not eroded > 0:
        return eroded, good

    start, col, val, diag, outlet = _spreading(
        wet, depth, ux, uy, half, cs, excursion, duration * KA / half, sea,
        nx, ny)
    one = np.zeros(nsed, REAL)
    settling = np.zeros(n)
    room_up = np.zeros(n)
    laid = np.zeros(n)
    for s in range(nsed):
        uc = np.float64(ucrit_sed[s])
        any_load = False
        for i in range(n):
            settling[i] = 0.0
            room_up[i] = 0.0
            any_load = any_load or load[s, i] > 0
            if wet[i]:
                room_up[i] = hw - flat[i]
                if vel[i] < uc:
                    settling[i] = (1.0 - (vel[i] / uc) ** 2) * \
                        min(ws_sed[s] * half / depth[i], 1.0)
        if not any_load:
            continue
        left, solved = _settle(start, col, val, diag, outlet, depth,
                               settling, load[s], room_up, laid)
        lost_each[s] += left * area
        good = solved and good
        for i in range(n):
            if laid[i] > 0:
                one[s] = laid[i]
                lay_column(store[i], count, one)
                flat[i] += laid[i]
                top[i % nx, i // nx] = flat[i]
        one[s] = 0.0
    return eroded, good


def move_by_tides(top, strata, cellside, timebeg, timeend, sealevel,
                  diameters, d, totals, mixing_depth=0.1):
    """Tidal currents, erosion and settling from timebeg to timeend (ka) at
    mean sea level sealevel; mixing_depth: thickness of the active layer of
    the bed (m). Returns the peak velocity (m/s)"""
    nx, ny = top.shape
    velocity = np.zeros((nx, ny), REAL)
    nsed = strata.nsed
    timebeg, timeend = REAL(timebeg), REAL(timeend)
    duration = REAL(timeend - timebeg)
    if nx * ny == 0 or not duration > 0 or \
            d.critical_velocity.size != nsed:
        return velocity
    rng = REAL(d.range)
    if len(d.time_curve):
        rng = REAL(rng * d.time_curve(
            REAL(REAL(0.5) * REAL(timebeg + timeend)), 1.0))
    if not rng > 0:
        return velocity
    ws = np.array([np.float64(settling_velocity(diameters[i]))
                   for i in range(nsed)])
    if totals.lost_each is None:
        totals.lost_each = np.zeros(nsed)
    eroded, good = _tides(
        top, strata.store, strata.count, strata.basement,
        np.float64(cellside), duration, np.float64(sealevel), np.float64(rng),
        np.float64(d.factor), np.asarray(d.critical_velocity, REAL), ws,
        np.float64(d.period), np.float64(d.open_depth),
        np.float64(d.excursion), np.float64(mixing_depth), velocity,
        totals.lost_each, _DX, _DY)
    if not good:
        raise ArithmeticError('tides: the flow or the load was not solved')
    totals.eroded += eroded
    return velocity
