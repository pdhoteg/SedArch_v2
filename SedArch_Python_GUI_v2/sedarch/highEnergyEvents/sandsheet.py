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
"""Sand sheets laid down from suspension by a high-energy flow.

The flow is steady and uniform while it runs; its suspended load is in
equilibrium with it; the sheet forms when the flow stops and the load
settles (Jaffe and Gelfenbaum 2007). For each grain class i:

  C_i(z) = C_ri exp(-w_i int_{z0}^{z} dz'/K(z'))            (suspension)
  C_ri   = gamma0 Cb f_i S_i / (1 + gamma0 S_i)             (reference)
  S_i    = u*^2 / u*cr_i^2 - 1   (0 below the threshold)    (excess stress)
  thickness = (1/Cb) sum_i int_{z0}^{h} C_i dz              (deposit)
  U(z)   = int_{z0}^{z} u*^2 / K dz',  speed = (1/h) int U dz

with u* the shear velocity, K the eddy viscosity (physics.eddy_viscosity),
z0 the bed roughness (physics.saltation_roughness, from the mean grain size),
w_i the settling velocity and u*cr_i the threshold shear velocity of class i,
gamma0 the resuspension coefficient, Cb the volume concentration of the bed
and f_i the share of class i in the bed.

forward_sheet: the sheet left by a flow of given speed (or shear velocity)
  and depth over a bed of given grain shares.
invert_sheet: the shear velocity and speed that leave a sheet of given
  thickness and grain shares (the bed shares are adjusted until the load
  matches the sheet, as in Jaffe and Gelfenbaum 2007).
grading: the vertical grain-size profile of the sheet, each grain reaching
  the bed after falling from its height at its settling velocity.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from .physics import (EDDY_PROFILES, G, SETTLING, bisect,
                      critical_shear_velocity, eddy_viscosity,
                      saltation_roughness)


@dataclass
class SheetSettings:
    grain_density: float = 2650.0         # kg/m3
    water_density: float = 1000.0         # kg/m3
    resuspension_coefficient: float = 1.4e-4
    bed_concentration: float = 0.65
    eddy_profile: str = 'laboratory'      # or 'linear'
    settling: str = 'dietrich'            # or 'ferguson_church'
    shape_factor: float = 0.7             # Corey (Dietrich settling only)
    roundness: float = 3.5                # Powers (Dietrich settling only)
    levels: int = 2000                    # heights in the water column


@dataclass
class Column:
    shear_velocity: float
    depth: float
    roughness: float
    speed: float
    diameters: np.ndarray                 # m
    settling: np.ndarray                  # m/s
    volume: np.ndarray                    # m3 of grains per m2, per class
    z: np.ndarray = field(repr=False, default=None)
    concentration: np.ndarray = field(repr=False, default=None)

    def thickness(self, bed_concentration):
        return float(self.volume.sum()) / bed_concentration

    def shares(self):
        t = self.volume.sum()
        return self.volume / t if t > 0 else np.zeros_like(self.volume)


def _settling(d, s: SheetSettings):
    if s.settling not in SETTLING:
        raise ValueError('settling must be one of: ' + ', '.join(SETTLING))
    if s.settling == 'dietrich':
        return SETTLING['dietrich'](d, s.grain_density, s.water_density,
                                    s.shape_factor, s.roundness)
    return SETTLING['ferguson_church'](d, s.grain_density, s.water_density)


def suspension(shear_velocity, depth, diameters, bed_shares,
               s: SheetSettings = SheetSettings()) -> Column:
    """Equilibrium suspended load of a steady, uniform flow"""
    if s.eddy_profile not in EDDY_PROFILES:
        raise ValueError('eddy_profile must be one of: '
                         + ', '.join(EDDY_PROFILES))
    d = np.atleast_1d(np.asarray(diameters, float))
    f = np.atleast_1d(np.asarray(bed_shares, float))
    f = f / f.sum()
    ws = _settling(d, s)
    ucr = critical_shear_velocity(d, s.grain_density, s.water_density)
    d_mean = float(np.sum(f * d))
    z0 = saltation_roughness(d_mean, shear_velocity, float(np.sum(f * ucr)))
    z = np.geomspace(z0, depth, s.levels)
    inv_k = 1.0 / eddy_viscosity(z, shear_velocity, depth, s.eddy_profile)
    dz = np.diff(z)
    mix = np.concatenate([[0.0], np.cumsum(0.5 * (inv_k[1:] + inv_k[:-1])
                                           * dz)])
    excess = np.maximum(shear_velocity ** 2 / ucr ** 2 - 1.0, 0.0)
    g0, cb = s.resuspension_coefficient, s.bed_concentration
    cref = g0 * cb * f * excess / (1.0 + g0 * excess)
    conc = cref[:, None] * np.exp(-ws[:, None] * mix[None, :])
    volume = np.trapezoid(conc, z, axis=1)
    u = shear_velocity ** 2 * mix
    speed = float(np.trapezoid(u, z)) / depth
    return Column(shear_velocity, depth, z0, speed, d, ws, volume, z, conc)


def _shear_for_thickness(thickness, depth, d, f, s):
    def miss(us):
        return suspension(us, depth, d, f, s).thickness(
            s.bed_concentration) - thickness
    lo = 0.5 * float(np.min(critical_shear_velocity(
        d, s.grain_density, s.water_density)))
    hi = 0.05
    while miss(hi) < 0:
        hi *= 2.0
        if hi > 50:
            raise ValueError('no shear velocity below 50 m/s suspends a '
                             'sheet this thick')
    lo = max(lo, 1e-4)
    return bisect(miss, lo, hi, tol=1e-9)


def shear_for_speed(speed, depth, diameters, bed_shares,
                    s: SheetSettings = SheetSettings()):
    """Shear velocity of a steady, uniform flow of the given depth-mean
    speed (m/s) and depth (m)"""
    def miss(us):
        return suspension(us, depth, diameters, bed_shares, s).speed - speed
    return bisect(miss, 1e-4, max(1.0, speed), tol=1e-10)


@dataclass
class SheetResult:
    shear_velocity: float
    speed: float
    depth: float
    roughness: float
    froude: float
    thickness: float
    bed_shares: np.ndarray
    sheet_shares: np.ndarray
    iterations: int
    converged: bool
    column: Column = field(repr=False, default=None)


def forward_sheet(depth, diameters, bed_shares, speed=None,
                  shear_velocity=None, s: SheetSettings = SheetSettings()):
    """Sheet left by a flow of given speed or shear velocity and depth"""
    if (speed is None) == (shear_velocity is None):
        raise ValueError('give either speed or shear_velocity')
    us = shear_velocity if shear_velocity is not None else \
        shear_for_speed(speed, depth, diameters, bed_shares, s)
    col = suspension(us, depth, diameters, bed_shares, s)
    f = np.asarray(bed_shares, float)
    return SheetResult(us, col.speed, depth, col.roughness,
                       col.speed / math.sqrt(G * depth),
                       col.thickness(s.bed_concentration), f / f.sum(),
                       col.shares(), 0, True, col)


def invert_sheet(thickness, depth, diameters, sheet_shares,
                 s: SheetSettings = SheetSettings(), tolerance=0.001,
                 iterations=500):
    """Shear velocity, speed and bed shares that suspend a sheet of the
    given thickness (m) and grain shares in a flow of the given depth (m).
    The shear velocity matches the thickness; the bed shares are scaled by
    sheet share / suspended share until every suspended share is within
    tolerance of the sheet share."""
    d = np.atleast_1d(np.asarray(diameters, float))
    obs = np.atleast_1d(np.asarray(sheet_shares, float))
    obs = obs / obs.sum()
    f = obs.copy()
    us = _shear_for_thickness(thickness, depth, d, f, s)
    done = False
    it = 0
    for it in range(1, iterations + 1):
        col = suspension(us, depth, d, f, s)
        got = col.shares()
        if np.max(np.abs(got - obs)) <= tolerance:
            done = True
            break
        ratio = np.where(got > 0, obs / np.where(got > 0, got, 1.0), 1.0)
        f = f * ratio
        f = f / f.sum()
        us = _shear_for_thickness(thickness, depth, d, f, s)
    col = suspension(us, depth, d, f, s)
    return SheetResult(us, col.speed, depth, col.roughness,
                       col.speed / math.sqrt(G * depth),
                       col.thickness(s.bed_concentration), f, col.shares(),
                       it, done, col)


def grading(col: Column, bed_concentration=0.65, slices=10):
    """Vertical grading of the sheet settled from column col: a list of
    (base, top (m above the sheet base), shares of the classes, mean
    diameter (m)), from the base up"""
    ws = col.settling
    z = col.z
    c = col.concentration
    # Grains of class i at height z land after z / w_i; the volume of class
    # i landed by time t is the load below w_i t.
    below = np.concatenate([np.zeros((len(ws), 1)),
                            np.cumsum(0.5 * (c[:, 1:] + c[:, :-1])
                                      * np.diff(z)[None, :], axis=1)], axis=1)
    t_end = float(col.depth / ws.min())
    times = np.concatenate([[0.0], np.geomspace(z[0] / ws.max(), t_end,
                                                4000)])
    landed = np.array([np.interp(np.minimum(ws[i] * times, col.depth), z,
                                 below[i]) for i in range(len(ws))])
    total = landed.sum(axis=0)
    out = []
    if total[-1] <= 0:
        return out
    marks = np.linspace(0.0, total[-1], slices + 1)
    per_class = np.array([np.interp(marks, total, landed[i])
                          for i in range(len(ws))])
    for k in range(slices):
        v = per_class[:, k + 1] - per_class[:, k]
        sh = v / v.sum() if v.sum() > 0 else v
        out.append((marks[k] / bed_concentration,
                    marks[k + 1] / bed_concentration, sh,
                    float(np.sum(sh * col.diameters))))
    return out
