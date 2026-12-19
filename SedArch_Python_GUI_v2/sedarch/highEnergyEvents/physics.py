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
"""Grain and flow relations shared by the high-energy event tools.

Units: SI (m, s, kg/m3) unless a name says otherwise.

Settling velocity
  dietrich_settling          Dietrich (1982), natural grains with a Corey
                             shape factor and a Powers roundness
  ferguson_church_settling   Ferguson and Church (2004), natural sand
Threshold of motion
  critical_shear_velocity    Shields curve in the form of Soulsby and
                             Whitehouse (1997)
Flow
  eddy_viscosity             linear (law of the wall) or the steady, uniform
                             laboratory profile of Gelfenbaum and Smith (1986)
  saltation_roughness        bed roughness z0 = d/30 + 0.056 delta_b, with the
                             saltation height delta_b of Wiberg and Rubin
                             (1989)
  bisect                     root of a function by bisection
"""

from __future__ import annotations

import math

import numpy as np

G = 9.81
KARMAN = 0.41
NU = 1.0e-6          # kinematic viscosity of water, m2/s


def dietrich_settling(d, grain_density=2650.0, water_density=1000.0,
                      shape_factor=0.7, roundness=3.5, nu=NU):
    """Settling velocity (m/s) of grains of diameter d (m), Dietrich (1982)"""
    d = np.asarray(d, float)
    s = (grain_density - water_density) / water_density
    ds = s * G * d ** 3 / nu ** 2
    x = np.log10(ds)
    r1 = (-3.76715 + 1.92944 * x - 0.09815 * x ** 2 - 0.00575 * x ** 3
          + 0.00056 * x ** 4)
    c = shape_factor
    r2 = (np.log10(1.0 - (1.0 - c) / 0.85)
          - (1.0 - c) ** 2.3 * np.tanh(x - 4.6)
          + 0.3 * (0.5 - c) * (1.0 - c) ** 2 * (x - 4.6))
    r3 = (0.65 - (c / 2.83) * np.tanh(x - 4.6)) ** (
        1.0 + (3.5 - roundness) / 2.5)
    w = r3 * 10.0 ** (r1 + r2)
    return np.cbrt(w * s * G * nu)


def ferguson_church_settling(d, grain_density=2650.0, water_density=1000.0,
                             nu=NU):
    """Settling velocity (m/s) of natural grains of diameter d (m),
    Ferguson and Church (2004), C1 = 18, C2 = 1"""
    d = np.asarray(d, float)
    s = (grain_density - water_density) / water_density
    return s * G * d ** 2 / (18.0 * nu + np.sqrt(0.75 * s * G * d ** 3))


SETTLING = {'dietrich': dietrich_settling,
            'ferguson_church': ferguson_church_settling}


def critical_shear_velocity(d, grain_density=2650.0, water_density=1000.0,
                            nu=NU):
    """Shear velocity (m/s) at the threshold of motion of grains of
    diameter d (m): Shields curve of Soulsby and Whitehouse (1997)"""
    d = np.asarray(d, float)
    s = (grain_density - water_density) / water_density
    dstar = d * (G * s / nu ** 2) ** (1.0 / 3.0)
    theta = 0.30 / (1.0 + 1.2 * dstar) + 0.055 * (1.0 - np.exp(-0.020 * dstar))
    return np.sqrt(theta * s * G * d)


def shields_shear_velocity(d, theta, grain_density, water_density):
    """Shear velocity (m/s) that moves a grain of diameter d (m) at the
    critical Shields number theta"""
    s = (grain_density - water_density) / water_density
    return math.sqrt(theta * s * G * d)


def eddy_viscosity(z, shear_velocity, depth, profile='laboratory'):
    """Eddy viscosity K(z) (m2/s); profile 'linear' or 'laboratory'
    (Gelfenbaum and Smith 1986)"""
    k = KARMAN * shear_velocity * z
    if profile == 'linear':
        return k
    x = z / depth
    return k * np.exp(-x - 3.2 * x ** 2 + (2.0 / 3.0) * 3.2 * x ** 3)


EDDY_PROFILES = ('laboratory', 'linear')


def saltation_roughness(d_mean, shear_velocity, critical):
    """Bed roughness z0 (m): Nikuradse grain roughness d/30 plus the
    roughness of saltating grains 0.056 delta_b (Wiberg and Rubin 1989)"""
    t = max(shear_velocity ** 2 / critical ** 2 - 1.0, 0.0)
    dcm = d_mean * 100.0
    a2 = 0.0204 * math.log(dcm) ** 2 + 0.0220 * math.log(dcm) + 0.0709
    saltation_height = d_mean * 0.68 * t / (1.0 + a2 * t)
    return d_mean / 30.0 + 0.056 * saltation_height


def bisect(f, lo, hi, tol=1e-10, iterations=200):
    """Root of f between lo and hi (f(lo) and f(hi) of opposite sign)"""
    flo = f(lo)
    fhi = f(hi)
    if flo == 0:
        return lo
    if fhi == 0:
        return hi
    if (flo > 0) == (fhi > 0):
        raise ValueError('no root between the bounds')
    for _ in range(iterations):
        mid = 0.5 * (lo + hi)
        fm = f(mid)
        if (fm > 0) == (flo > 0):
            lo, flo = mid, fm
        else:
            hi = mid
        if hi - lo <= tol * max(1.0, abs(mid)):
            break
    return 0.5 * (lo + hi)
