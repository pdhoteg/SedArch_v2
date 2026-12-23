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
"""Platform-top trajectory and the backstepping of the carbonate platform
(platform_trajectory), as the analysis of the 2025 CarboCAT does it
(github.com/LivUniQuest/CarboCAT, Apache-2.0; written anew from its
rules).

- The platform top at the end of each step: the nodes whose water is
  shallower than the depth at which the production of the factory that
  reaches deepest falls to platform_top_rate (the 2025 CarboCAT: 100 m/My,
  for its deepest factory).
- Its connected areas (8 neighbours), the largest of them and its
  centroid.
- Backstepping time (BsT, km2/My): the fastest loss of the largest area
  from one step to the next after the first 20 steps, counted only if
  the area stays over 0.1 km2 for the 70 steps after it.
- Backstepping distance (BsD): the centroids seen from the first one;
  those at least one cell from it (RESOLVED) are tested for one
  direction: at least 0.3 of them in one bin of 20 degrees and no more
  than 9 bins holding any. If so, the distance
  from the first centroid to the last, else 1 cell.
- Backstepping metric BsM = (BsD / nx) (BsT / grid area), with BsD in
  cells and nx the number of cells along x.

Our choices: the factory that reaches deepest is found among the
factories (theirs: the third); steps without a platform top are left out
of the centroid track (theirs: not defined), and the track starts at the
first step with one; the azimuth bins sit at multiples of 20 degrees; the
cutoff depth is sought between 1 and 100 m, as theirs. BsD is our own
measure, after a review of theirs, in two ways: (1) centroids less than
one cell from the first are left out of the direction test, since a move
below the grid spacing has no resolved direction (in theirs such early
jitter alone can fill more than 9 bins and hide a backstep of tens of
cells); (2) the distance is the net move of the platform top, first
centroid to last, not that of the last centroid inside the bin, which
cuts short a path that bends. The bins stay fixed: an arc placed where
it holds most centroids also passes a field of pinnacles whose largest
member wanders over a wide fan, which is no backstep.
"""
from __future__ import annotations

import math

import numpy as np

from .._jit import njit

WIND_UP = 20          # steps before the loss of area is looked for
WINDOW = 70           # steps over which the area must stay
MIN_AREA = 0.1        # km2
BIN = 20.0            # degrees
PROB = 0.3            # share of the centroids in the dominant bin
MAX_BINS = 9          # bins holding any centroid at most
RESOLVED = 1.0        # cells: centroids nearer the first have no azimuth


def cutoff_depth(rate, threshold, lo=1.0, hi=100.0):
    """Water depth (m) in [lo, hi] at which the production rate(w) (m/ka,
    falling with depth) equals threshold; lo above its largest value, hi
    below its smallest (as the 2025 CarboCAT)"""
    a, b = rate(lo), rate(hi)
    if threshold > max(a, b):
        return lo
    if threshold < min(a, b):
        return hi
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if rate(mid) > threshold:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


@njit
def largest_area(mask):
    """Connected areas (8 neighbours) of mask (nx, ny): their number, the
    cells of the largest and its centroid (x, y in cells, node 0 at 0)"""
    nx, ny = mask.shape
    lab = np.zeros((nx, ny), np.int64)
    qx = np.empty(nx * ny, np.int64)
    qy = np.empty(nx * ny, np.int64)
    count = 0
    best = 0
    bx = np.nan
    by = np.nan
    for i in range(nx):
        for j in range(ny):
            if not mask[i, j] or lab[i, j]:
                continue
            count += 1
            lab[i, j] = count
            qx[0] = i
            qy[0] = j
            head = 0
            tail = 1
            sx = 0.0
            sy = 0.0
            while head < tail:
                x = qx[head]
                y = qy[head]
                head += 1
                sx += x
                sy += y
                for di in range(-1, 2):
                    for dj in range(-1, 2):
                        a = x + di
                        b = y + dj
                        if a < 0 or a >= nx or b < 0 or b >= ny:
                            continue
                        if mask[a, b] and not lab[a, b]:
                            lab[a, b] = count
                            qx[tail] = a
                            qy[tail] = b
                            tail += 1
            if tail > best:
                best = tail
                bx = sx / tail
                by = sy / tail
    return count, best, bx, by


def backstepping(area, cx, cy, dt_my, nx, ny, cell_km2):
    """BsT (km2/My), its step, BsD (cells), its step, BsM from the largest
    area (km2; nan without a platform top) and its centroid (cells) of each
    step"""
    area = np.asarray(area, float)
    n = len(area)
    bst, tidx = 0.0, 0
    if n > WIND_UP + 1:
        drop = (area[WIND_UP - 1:n - 1] - area[WIND_UP:n]) / dt_my
        if np.any(np.isfinite(drop)):
            k = int(np.nanargmax(drop))
            tidx = k + WIND_UP          # the step after the fastest loss
            end = min(n, tidx + WINDOW + 1)
            after = area[tidx:end]
            keep = np.any(np.isfinite(after)) and \
                np.nanmin(after) > MIN_AREA
            bst = float(drop[k]) if keep else 0.0
    ok = np.isfinite(cx) & np.isfinite(cy)
    idx = np.nonzero(ok)[0]
    bsd, didx = 1.0, 0
    if len(idx) > 1:
        x0, y0 = cx[idx[0]], cy[idx[0]]
        rx = cx[idx[1:]] - x0
        ry = cy[idx[1:]] - y0
        th = np.degrees(np.arctan2(ry, rx))
        rad = np.hypot(rx, ry)
        far = np.nonzero(rad >= RESOLVED)[0]
        if len(far):
            b = np.floor(th[far] / BIN).astype(int)
            bins, counts = np.unique(b, return_counts=True)
            if counts.max() / counts.sum() >= PROB and \
                    len(bins) <= MAX_BINS:
                bsd = float(rad[-1])
                didx = int(idx[-1])
    bsm = (bsd / nx) * (bst / (nx * ny * cell_km2))
    return bst, tidx, bsd, didx, bsm
