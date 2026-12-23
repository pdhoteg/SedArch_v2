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
"""Wave energy (refraction, dissipation) and its vectors."""

from __future__ import annotations

import math
import sys

import numpy as np

from ..core.grid_ops import (add_radial_to_cartesian, cum_sum,
                             interpolate_value, rotate_grid,
                             unrotate_angle_grid, unrotate_grid_accum)
from .. import numerics as nm
from ..numerics import REAL

_ZERO = REAL(0.0)
_HALF = REAL(0.5)
_TWO = REAL(2.0)


_sqrt = np.sqrt  # Correctly rounded everywhere


def simulate_waves(top, cellside, timebeg, timeend, sealevel_curve, groups,
                   erg, ergvx, ergvy, err=sys.stderr):
    """Add the wave energy and its vectors of the wave groups
    (config.WaveGroup) to erg, ergvx, ergvy"""
    timebeg = REAL(timebeg)
    timeend = REAL(timeend)
    time = (timebeg + timeend) / _TWO
    sealev_start = interpolate_value(sealevel_curve, timebeg, 0.0)
    sealev_end = interpolate_value(sealevel_curve, timeend, 0.0)
    sealev = (sealev_start + sealev_end) / _TWO
    for ig, g in enumerate(groups):
        if not wave_group(top, cellside, sealev, time, g, erg, ergvx, ergvy):
            print(f'WAVE module: no sources in group {ig + 1}', file=err)
            return False
    return True


def wave_group(top, cellside, sealev, time, group, erg, ergvx, ergvy):
    """Waves of one group; False if it has no sources"""
    wft = interpolate_value(group.time_curve, time, 1.0) * REAL(group.factor)
    src = np.asarray(group.sources)
    numsrcs = src.shape[1] if src.ndim == 2 else 0
    if numsrcs <= 0:
        return False
    for isrc in range(numsrcs):
        wave_source(top, cellside, sealev, wft, src[:, isrc], erg, ergvx,
                    ergvy)
    return True


def wave_source(top, cellside, sealev, wave_factor_time, wave_source_col,
                erg, ergvx, ergvy):
    azim = REAL(wave_source_col[0]) - REAL(180.0)
    height = REAL(wave_source_col[1]) * REAL(wave_factor_time)
    period = REAL(wave_source_col[2])
    rotgrid = rotate_grid(top, azim)
    orthoerg, orthoaz = wave_power_ortho(rotgrid, cellside, sealev, height,
                                         period)
    srcerg = np.zeros(top.shape, REAL)
    unrotate_grid_accum(srcerg, azim, orthoerg)
    erg += srcerg
    ergaz = np.zeros(top.shape, REAL)
    unrotate_angle_grid(ergaz, azim, orthoaz)
    add_radial_to_cartesian(ergvx, ergvy, ergaz, srcerg)
    return True


def wave_vel(wperiod, depth):
    wperiod = REAL(wperiod)
    depth = REAL(depth)
    if depth <= 0:
        return _ZERO
    deepc = REAL(9.81) / REAL(6.28) * wperiod
    wlen = deepc * wperiod
    wnum = REAL(6.28) / wlen
    return REAL(math.sqrt(float(REAL(9.81) / wnum) *
                         math.tanh(float(wnum * depth))))


def _wave_vel_array(wperiod, depth):
    """wave_vel elementwise (array of depths)"""
    deepc = REAL(9.81) / REAL(6.28) * wperiod
    wlen = deepc * wperiod
    wnum = REAL(6.28) / wlen
    out = np.zeros(depth.shape, REAL)
    wet = depth > 0
    if wet.any():
        a = float(REAL(9.81) / wnum)
        out[wet] = _sqrt(a * nm.tanh((wnum * depth[wet]).astype(REAL))
                         ).astype(REAL)
    return out


def wave_vel_field(top, sealevel, wperiod):
    depth = (REAL(sealevel) - top).astype(REAL)
    return _wave_vel_array(REAL(wperiod), depth)


def wave_power_ortho(orthotop, cellside, sealev, wheight, wperiod):
    """(orthoerg, orthoaz): power dissipated and wave azimuth [deg]"""
    sealev = REAL(sealev)
    cellside = REAL(cellside)
    wheight = REAL(wheight)
    wperiod = REAL(wperiod)
    nx, ny = orthotop.shape
    orthoerg = np.zeros((nx, ny), REAL)
    orthoaz = np.zeros((nx, ny), REAL)
    wavevel = wave_vel_field(orthotop, sealev, wperiod)
    ergline = np.ones(nx, REAL)
    xtemp = np.ones(nx, REAL)
    cum_sum(xtemp)

    k = REAL(0.01)
    rad2deg = REAL(180.0) / REAL(3.1415926)
    rad2deg_d = float(rad2deg)
    cel_deep = REAL(9.81) * wperiod * wperiod / REAL(6.28)
    wlen_deep = cel_deep * wperiod
    negcs_k = -cellside  # (-cellside * r) * k

    ergline[(orthotop[:, 0] - sealev) > 0] = 0

    ixs = np.arange(nx)
    inner = (ixs > 0) & (ixs < nx - 1)
    for iy in range(ny):
        wv = wavevel[:, iy]
        vleft = np.empty(nx, REAL)
        vright = np.empty(nx, REAL)
        vleft[0] = wv[0]
        vleft[1:] = wv[:-1]
        vright[-1] = wv[-1]
        vright[:-1] = wv[1:]
        dvx = vleft - vright
        dvx[inner] = dvx[inner] / _TWO
        az = nm.atan2(dvx, wv)
        orthoaz[:, iy] = (az * rad2deg_d).astype(REAL)
        pos = wv > 0
        dx = np.zeros(nx, REAL)
        dx[pos] = dvx[pos] / wv[pos]
        col = orthotop[:, iy]
        for ix in np.nonzero((dx > 1) | (dx < -1))[0]:
            d = dx[ix]
            if d > 1:
                for i in range(1, min(int(math.floor(d)), nx - ix - 1) + 1):
                    if col[ix + i] > sealev:
                        dx[ix] = REAL(i)
                        break
            else:
                for i in range(-1, max(int(math.ceil(d)), -ix) - 1, -1):
                    if col[ix + i] > sealev:
                        dx[ix] = REAL(i)
                        break
        xtemp += dx
        shift_wave_energy(xtemp, ergline)

        depnew = (sealev - col).astype(REAL)
        if iy > 0:
            depold = (sealev - orthotop[:, iy - 1]).astype(REAL)
        else:
            depold = depnew
        depmean = (depold + depnew) / _TWO
        wet = (depnew > 0) & (depmean > 0)
        erow = orthoerg[:, iy]
        if wet.any():
            dm_ = depmean[wet]
            wlen = wlen_deep * _wave_vel_array(wperiod, dm_) / cel_deep
            r = nm.exp((REAL(-6.28) * dm_ / wlen).astype(REAL)).astype(REAL)
            fac = nm.exp((negcs_k * r * k).astype(REAL)).astype(REAL)
            el = ergline[wet]
            ergnew = el * fac
            erow[wet] = el - ergnew
            ergline[wet] = ergnew
        dry = ~wet
        erow[dry] = ergline[dry]
        ergline[dry] = 0

    ppd = REAL(480.0) * wheight * wheight * wperiod
    orthoerg *= ppd
    return orthoerg, orthoaz


def _add_wave_segment(xa, va, xb, vb, vals):
    nx = len(vals)
    if xa > xb:
        xa, xb = xb, xa
        va, vb = vb, va
    length = xb - xa
    if length <= 0:
        i = int(math.floor(xa + _HALF))
        if 0 <= i < nx:
            vals[i] = vals[i] + (va + vb) / _TWO
        return
    ca = max(xa, REAL(-0.5))
    cb = min(xb, REAL(nx) - _HALF)
    if ca >= cb:
        return
    ibeg = max(int(math.floor(ca + _HALF)), 0)
    iend = min(int(math.floor(cb + _HALF)), nx - 1)
    dv = vb - va
    for i in range(ibeg, iend + 1):
        fi = REAL(i)
        s0 = max(ca, fi - _HALF)
        s1 = min(cb, fi + _HALF)
        if s1 <= s0:
            continue
        z0 = va + dv * (s0 - xa) / length
        z1 = va + dv * (s1 - xa) / length
        vals[i] = vals[i] + (z0 + z1) / _TWO * (s1 - s0) / length


def shift_wave_energy(xpos, vals):
    """Shift wave energy to new ray positions and resample at the nodes
    (xpos, vals arrays, in place)"""
    nx = len(vals)
    if nx == 0:
        return
    if nx == 1:
        xpos[0] = 0
        return
    valsnew = [_ZERO] * nx
    xp = [REAL(x) for x in xpos]
    vl = [REAL(x) for x in vals]
    for ix in range(1, nx):
        _add_wave_segment(xp[ix - 1], vl[ix - 1], xp[ix], vl[ix], valsnew)
    h0 = vl[0] / _TWO
    _add_wave_segment(xp[0] - _HALF, h0, xp[0], h0, valsnew)
    hn = vl[nx - 1] / _TWO
    _add_wave_segment(xp[nx - 1], hn, xp[nx - 1] + _HALF, hn, valsnew)
    vals[:] = valsnew
    xpos[:] = np.arange(nx, dtype=REAL)
