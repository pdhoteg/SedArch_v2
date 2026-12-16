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
"""Hydraulics of inland extreme and outburst floods.

manning_depth   flow depth (m) of a discharge Q (m3/s) in a rectangular
                channel of width w (m), bed slope s and Manning roughness n:
                Q = w h R^(2/3) s^(1/2) / n, R = w h / (w + 2 h)
largest_boulder side (m) of the largest cube a flow of speed u rolls
                (Nandasena et al. 2011, submerged, flat bed, a = b = c):
                u^2 = 2 (rho_s/rho_w - 1) g c / (Cd + Cl)
"""

from __future__ import annotations

import numpy as np

from .physics import G, bisect


def manning_speed(depth, width, slope, roughness):
    r = width * depth / (width + 2.0 * depth)
    return r ** (2.0 / 3.0) * np.sqrt(slope) / roughness


def manning_depth(discharge, width, slope, roughness):
    """Flow depth (m) and speed (m/s)"""
    def miss(h):
        return width * h * manning_speed(h, width, slope, roughness) - \
            discharge
    if miss(1e-6) >= 0:          # a trickle: shallower than 1 micrometre
        return 1e-6, manning_speed(1e-6, width, slope, roughness)
    hi = 1.0
    while miss(hi) < 0:
        hi *= 2.0
    h = bisect(miss, 1e-6, hi, tol=1e-12)
    return h, manning_speed(h, width, slope, roughness)


def largest_boulder(speed, grain_density=2650.0, water_density=1000.0,
                    drag=1.95, lift=0.178):
    """Side (m) of the largest cube rolled by a flow of the given speed"""
    rel = grain_density / water_density - 1.0
    return np.asarray(speed) ** 2 * (drag + lift) / (2.0 * rel * G)


def engelund_hansen_factor(discharge, width, slope, roughness, diameter,
                           grain_density=2650.0, water_density=1000.0,
                           bed_concentration=0.65):
    """The transport factor (capacity = factor x Q x S, deposit volume)
    of a channel from the Engelund and Hansen (1967) total load
        q_s = 0.05 U^2 sqrt(d / (g (s - 1))) theta^1.5,
        theta = h S / ((s - 1) d)
    at the Manning depth and speed of the discharge (diameter in m)"""
    h, u = manning_depth(discharge, width, slope, roughness)
    rel = grain_density / water_density - 1.0
    theta = h * slope / (rel * diameter)
    qs = 0.05 * u * u * np.sqrt(diameter / (G * rel)) * theta ** 1.5
    return float(width * qs / (bed_concentration * discharge * slope))


def path_slope(top, sea, ix, iy, cellside):
    """Mean slope along the steepest descent from (ix, iy) to the sea, a
    pit or the grid edge (at least 1e-4)"""
    nx, ny = top.shape
    z0 = float(top[ix, iy])
    length = 0.0
    seen = set()
    while (ix, iy) not in seen and top[ix, iy] >= sea:
        seen.add((ix, iy))
        best, step = None, 0.0
        for dx, dy, f in ((-1, 0, 1.0), (1, 0, 1.0), (0, -1, 1.0),
                          (0, 1, 1.0), (-1, -1, 1.4142135623730951),
                          (1, -1, 1.4142135623730951),
                          (-1, 1, 1.4142135623730951),
                          (1, 1, 1.4142135623730951)):
            jx, jy = ix + dx, iy + dy
            if not (0 <= jx < nx and 0 <= jy < ny):
                continue
            g = (top[ix, iy] - top[jx, jy]) / (f * cellside)
            if g > 0 and (best is None or g > step):
                best, step = (jx, jy, f), g
        if best is None:
            break
        ix, iy = best[0], best[1]
        length += best[2] * cellside
    if length <= 0:
        return 1e-4
    return max((z0 - float(top[ix, iy])) / length, 1e-4)


def median_diameter(diameters_mm, shares):
    """d50 (mm) of a mixture of classes, by log interpolation"""
    d = np.asarray(diameters_mm, float)
    f = np.asarray(shares, float)
    if f.sum() <= 0:
        return float(np.exp(np.mean(np.log(d))))
    o = np.argsort(d)
    d, f = d[o], f[o] / f.sum()
    c = np.cumsum(f)
    k = int(np.searchsorted(c, 0.5))
    if k == 0:
        return float(d[0])
    lo, hi = c[k - 1], c[k]
    t = (0.5 - lo) / (hi - lo) if hi > lo else 0.0
    return float(np.exp(np.log(d[k - 1]) + t * (np.log(d[k]) -
                                                  np.log(d[k - 1]))))
