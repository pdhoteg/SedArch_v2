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
"""Flow depth and speed from the largest moved grain and the inland reach
of suspended sand (Moore et al. 2007).

  u*  = sqrt(theta_cr (rho_s/rho_w - 1) g D)       largest moved grain, D its
                                                   intermediate axis
  U   = (u*/kappa) (ln(h/z0) - 1 + z0/h)           depth-mean law of the wall,
                                                   z0 = D84/30
  h / w_s = L / U                                  a grain settling from the
                                                   top of the flow travels L

Two equations, two unknowns (depth h, speed U). The reach L is a minimum
when the far end of the sheet may have been lost, so h is a minimum too;
U changes little with L.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from .physics import G, KARMAN, bisect, shields_shear_velocity


def mean_speed(shear_velocity, depth, roughness):
    """Depth-mean speed (m/s) of a law-of-the-wall flow"""
    return shear_velocity / KARMAN * (math.log(depth / roughness) - 1.0
                                      + roughness / depth)


@dataclass
class AdvectionResult:
    shear_velocity: float
    depth: float
    speed: float
    froude: float


def depth_and_speed(shear_velocity, roughness, settling_velocity, reach):
    """Depth (m) and speed (m/s) at which a grain of the given settling
    velocity (m/s), suspended to the top of the flow, travels reach (m)"""
    def miss(h):
        return h * mean_speed(shear_velocity, h, roughness) - \
            reach * settling_velocity
    lo = roughness * math.e * 1.0001
    hi = 1.0
    while miss(hi) < 0:
        hi *= 2.0
        if hi > 1e5:
            raise ValueError('no depth below 100 km fits')
    h = bisect(miss, lo, hi)
    u = mean_speed(shear_velocity, h, roughness)
    return AdvectionResult(shear_velocity, h, u, u / math.sqrt(G * h))


def largest_grain_shear_velocity(diameter, critical_shields,
                                 grain_density, water_density):
    """Shear velocity (m/s) that just moves the largest grain found"""
    return shields_shear_velocity(diameter, critical_shields, grain_density,
                                  water_density)
