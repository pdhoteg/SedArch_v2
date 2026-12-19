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
"""Delaunay triangulation of scattered points and linear interpolation on it
(used to import surfaces).

Bowyer-Watson on points snapped to an integer lattice of at most 2^26 steps
over the data extent, so the geometric tests are exact (Python integers).
The insertion order, cavity search and triangle numbering are fixed, so
ties (points on one circle) are always resolved the same way.
"""

from __future__ import annotations

import math

import numpy as np

KM = 1 << 26


def llround(x: float) -> int:
    """C llround: nearest integer, halves away from zero"""
    if x < 0:
        return -llround(-x)
    r = math.floor(x)
    if x - r >= 0.5:
        r += 1
    return int(r)


def _hilbert(x: int, y: int) -> int:
    n = 1 << 16
    d = 0
    s = n // 2
    while s > 0:
        rx = 1 if (x & s) > 0 else 0
        ry = 1 if (y & s) > 0 else 0
        d += s * s * ((3 * rx) ^ ry)
        if ry == 0:
            if rx == 1:
                x = n - 1 - x
                y = n - 1 - y
            x, y = y, x
        s //= 2
    return d


class Triangulation:
    def __init__(self):
        self.ix = []
        self.iy = []
        self.z = []
        self.tv = []  # Vertices of each triangle [a, b, c], counterclockwise
        self.tn = []  # Neighbour opposite each vertex (-1 if none)
        self.npts = 0
        self.x0 = 0.0
        self.y0 = 0.0
        self.step = 1.0
        self.hint = 0
        self.kd_x = None
        self.kd_y = None
        self.kd_i = None

    def _orient(self, a, b, px, py):
        ax = self.ix[a]
        ay = self.iy[a]
        v = (self.ix[b] - ax) * (py - ay) - (self.iy[b] - ay) * (px - ax)
        return (v > 0) - (v < 0)

    def _in_circle(self, t, px, py):
        v = self.tv[t]
        ix, iy = self.ix, self.iy
        adx = ix[v[0]] - px
        ady = iy[v[0]] - py
        bdx = ix[v[1]] - px
        bdy = iy[v[1]] - py
        cdx = ix[v[2]] - px
        cdy = iy[v[2]] - py
        alift = adx * adx + ady * ady
        blift = bdx * bdx + bdy * bdy
        clift = cdx * cdx + cdy * cdy
        det = (alift * (bdx * cdy - cdx * bdy) +
               blift * (cdx * ady - adx * cdy) +
               clift * (adx * bdy - bdx * ady))
        return det > 0

    def _locate(self, px, py, start):
        t = start
        maxsteps = len(self.tv) + 16
        for step in range(maxsteps):
            v = self.tv[t]
            nxt = -2
            for j in range(3):
                k = (j + step) % 3
                if self._orient(v[(k + 1) % 3], v[(k + 2) % 3], px, py) < 0:
                    nxt = self.tn[t][k]
                    break
            if nxt == -2:
                return t
            if nxt == -1:
                return -1
            t = nxt
        for it, v in enumerate(self.tv):
            if (self._orient(v[0], v[1], px, py) >= 0 and
                    self._orient(v[1], v[2], px, py) >= 0 and
                    self._orient(v[2], v[0], px, py) >= 0):
                return it
        return -1

    def _insert(self, ip, mark, stamp):
        px = self.ix[ip]
        py = self.iy[ip]
        t = self._locate(px, py, self.hint)
        if t < 0:
            return stamp
        for k in range(3):
            vk = self.tv[t][k]
            if self.ix[vk] == px and self.iy[vk] == py:
                return stamp
        tv, tn = self.tv, self.tn
        cavity = []
        stack = []
        boundary = []
        stamp += 1
        if len(mark) < len(tv) + 8:
            mark.extend([0] * (2 * len(tv) + 8 - len(mark)))
        mark[t] = stamp
        stack.append(t)
        while stack:
            c = stack.pop()
            cavity.append(c)
            for k in range(3):
                nb = tn[c][k]
                if nb >= 0 and mark[nb] == stamp:
                    continue
                if nb >= 0 and self._in_circle(nb, px, py):
                    mark[nb] = stamp
                    stack.append(nb)
                else:
                    boundary.append((tv[c][(k + 1) % 3], tv[c][(k + 2) % 3],
                                     nb))
        m = len(boundary)
        slots = []
        for i in range(m):
            if i < len(cavity):
                slots.append(cavity[i])
            else:
                slots.append(len(tv))
                tv.append([0, 0, 0])
                tn.append([-1, -1, -1])
        for i in range(m):
            a, b, outer = boundary[i]
            s = slots[i]
            tv[s] = [a, b, ip]
            tn[s] = [-1, -1, outer]
            if outer >= 0:
                ov = tv[outer]
                for k in range(3):
                    if ov[(k + 1) % 3] == b and ov[(k + 2) % 3] == a:
                        tn[outer][k] = s
        for i in range(m):
            nt = tn[slots[i]]
            for j in range(m):
                if boundary[j][0] == boundary[i][1]:
                    nt[0] = slots[j]
                if boundary[j][1] == boundary[i][0]:
                    nt[1] = slots[j]
        self.hint = slots[0]
        return stamp

    def _snap_x(self, x):
        return llround((x - self.x0) / self.step)

    def _snap_y(self, y):
        return llround((y - self.y0) / self.step)

    def build(self, x, y, z) -> int:
        self.tv = []
        self.tn = []
        self.ix = []
        self.iy = []
        self.z = []
        self.npts = 0
        self.hint = 0
        n = min(len(x), len(y), len(z))
        if n == 0:
            return 0
        xmin = xmax = x[0]
        ymin = ymax = y[0]
        for i in range(1, n):
            xmin = min(xmin, x[i])
            xmax = max(xmax, x[i])
            ymin = min(ymin, y[i])
            ymax = max(ymax, y[i])
        self.x0 = xmin
        self.y0 = ymin
        extent = max(xmax - xmin, ymax - ymin)
        self.step = extent / float(KM) if extent > 0.0 else 1.0

        sx = [0] * n
        sy = [0] * n
        key = [0] * n
        for i in range(n):
            sx[i] = min(max(self._snap_x(x[i]), 0), KM)
            sy[i] = min(max(self._snap_y(y[i]), 0), KM)
            key[i] = _hilbert(min(sx[i] >> 10, 65535),
                              min(sy[i] >> 10, 65535))
        order = sorted(range(n), key=lambda i: key[i])  # Stable

        self.ix = [sx[o] for o in order] + [-KM, 5 * KM, -KM]
        self.iy = [sy[o] for o in order] + [-KM, -KM, 5 * KM]
        self.z = [z[o] for o in order]
        self.npts = n
        self.tv.append([n, n + 1, n + 2])
        self.tn.append([-1, -1, -1])

        mark = []
        stamp = 0
        used = [False] * n
        for i in range(n):
            ntri = len(self.tv)
            stamp = self._insert(i, mark, stamp)
            used[i] = len(self.tv) != ntri

        idx = [i for i in range(n) if used[i]]
        self.kd_i = np.array(idx, np.int64)
        self.kd_x = np.array([self.ix[i] for i in idx], np.float64)
        self.kd_y = np.array([self.iy[i] for i in idx], np.float64)
        self.hint = 0
        return len(idx)

    def _is_helper(self, iv):
        return iv >= self.npts

    def interpolate(self, px, py):
        """Linear interpolation at (px, py); None outside the convex hull"""
        if self.npts == 0:
            return None
        qx = (px - self.x0) / self.step
        qy = (py - self.y0) / self.step
        if qx < -1.0 or qy < -1.0 or qx > KM + 1.0 or qy > KM + 1.0:
            return None
        sx = llround(qx)
        sy = llround(qy)
        t = self._locate(sx, sy, self.hint)
        if t < 0:
            return None
        self.hint = t
        v = self.tv[t]
        nhelp = sum(1 for k in range(3) if self._is_helper(v[k]))
        ix, iy, z = self.ix, self.iy, self.z
        if nhelp == 0:
            ax, ay = float(ix[v[0]]), float(iy[v[0]])
            bx, by = float(ix[v[1]]), float(iy[v[1]])
            cx, cy = float(ix[v[2]]), float(iy[v[2]])
            det = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax)
            la = ((bx - qx) * (cy - qy) - (by - qy) * (cx - qx)) / det
            lb = ((cx - qx) * (ay - qy) - (cy - qy) * (ax - qx)) / det
            lc = 1.0 - la - lb
            return la * z[v[0]] + lb * z[v[1]] + lc * z[v[2]]
        if nhelp == 1:
            k = 0 if self._is_helper(v[0]) else (1 if self._is_helper(v[1])
                                                  else 2)
            a = v[(k + 1) % 3]
            b = v[(k + 2) % 3]
            if self._orient(a, b, sx, sy) != 0:
                return None
            ax, ay = float(ix[a]), float(iy[a])
            ex = float(ix[b]) - ax
            ey = float(iy[b]) - ay
            s = ((qx - ax) * ex + (qy - ay) * ey) / (ex * ex + ey * ey)
            s = min(1.0, max(0.0, s))
            return (1.0 - s) * z[a] + s * z[b]
        return None

    def nearest(self, px, py) -> float:
        """Value of the nearest data point (ties: the first vertex)"""
        if self.kd_i is None or self.kd_i.size == 0:
            return float('nan')
        qx = (px - self.x0) / self.step
        qy = (py - self.y0) / self.step
        dx = self.kd_x - qx
        dy = self.kd_y - qy
        d = dx * dx + dy * dy
        best = d.min()
        ibest = int(self.kd_i[d == best].min())
        return self.z[ibest]
