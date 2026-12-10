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
