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
"""Wave-induced (longshore) currents and the sediment they move.

Where waves reach a shore at an angle, the alongshore part of the wave
energy drives a current in the surf zone. The drive is the alongshore part
of the smoothed wave energy vector (WAVE_ERGVX_MAP, WAVE_ERGVY_MAP), times
the cosine of the angle to the shore normal and the factor; the current
tapers from the drive at the shore to 0 at max_depth. The current erodes
the top of the columns and carries the load to the downstream neighbours,
in increments of at most 0.1 m.
"""

from __future__ import annotations

import numpy as np

from .._jit import njit
from ..core.exchange import STEP, copy_mobility, erode_column
from ..core.strata import lay_column
from ..numerics import REAL

ENERGY_PASSES = 10  # smoothing passes for the wave energy
CONTOUR_PASSES = 4  # smoothing passes for the contours
DRIVE_PASSES = 2  # smoothing passes for the drive
MAX_INCREMENTS = 5000


def _smoothed(a):
    """a after one explicit diffusion step on the five-point stencil with no
    flux through the edges: half of each node plus an eighth of each of its
    four neighbours, a neighbour outside the grid having the node's value"""
    p = np.pad(a, 1, mode='edge')
    return 0.5 * p[1:-1, 1:-1] + 0.125 * (p[:-2, 1:-1] + p[2:, 1:-1] +
                                          p[1:-1, :-2] + p[1:-1, 2:])


def wave_current_drive(top, sealevel, factor, energy_x, energy_y):
    """(drivex, drivey): current drive (m/s) of the wet nodes"""
    nx, ny = top.shape
    drivex = np.zeros((nx, ny), REAL)
    drivey = np.zeros((nx, ny), REAL)
    factor = REAL(factor)
    if factor <= 0 or energy_x.shape != (nx, ny):
        return drivex, drivey
    ztop = top
    for _ in range(CONTOUR_PASSES):
        ztop = _smoothed(ztop)
    sex, sey = energy_x, energy_y
    for _ in range(ENERGY_PASSES):
        sex = _smoothed(sex)
        sey = _smoothed(sey)
    ix = np.arange(nx)
    iy = np.arange(ny)
    ixw = np.maximum(ix - 1, 0)
    ixe = np.minimum(ix + 1, nx - 1)
    iys = np.maximum(iy - 1, 0)
    iyn = np.minimum(iy + 1, ny - 1)
    dxn = (ixe - ixw).astype(REAL)[:, None]
    dyn = (iyn - iys).astype(REAL)[None, :]
    gx = (ztop[ixe, :] - ztop[ixw, :]) / dxn
    gy = (ztop[:, iyn] - ztop[:, iys]) / dyn
    emod = np.sqrt(sex * sex + sey * sey)
    gmod = np.sqrt(gx * gx + gy * gy)
    on = (top < sealevel) & (emod > 0) & (gmod > REAL(1.0e-6))
    with np.errstate(divide='ignore', invalid='ignore'):
        nxu = gx / gmod
        nyu = gy / gmod
        en = sex * nxu + sey * nyu
        tx = sex - en * nxu
        ty = sey - en * nyu
        cosang = np.abs(en) / emod
        dx = factor * tx * cosang
        dy = factor * ty * cosang
    drivex[on] = dx[on]
    drivey[on] = dy[on]
    for _ in range(DRIVE_PASSES):
        drivex = _smoothed(drivex)
        drivey = _smoothed(drivey)
    dry = top >= sealevel
    drivex[dry] = 0
    drivey[dry] = 0
    return drivex, drivey


@njit
def _surf_zone_current(depth, max_depth, drivex, drivey):
    zero = REAL(0.0)
    if depth <= 0 or depth >= max_depth:
        return zero, zero
    taper = REAL(1.0) - depth / max_depth
    vx = drivex * taper
    vy = drivey * taper
    speed = np.sqrt(vx * vx + vy * vy)
    vmax = REAL(2.0)
    if speed > vmax:
        vx = vx * (vmax / speed)
        vy = vy * (vmax / speed)
    return vx, vy


@njit
def _current_map(top, sealevel, max_depth, drivex, drivey, curvx, curvy):
    nx, ny = top.shape
    for iy in range(ny):
        for ix in range(nx):
            vx, vy = _surf_zone_current(sealevel - top[ix, iy], max_depth,
                                        drivex[ix, iy], drivey[ix, iy])
            curvx[ix, iy] = vx
            curvy[ix, iy] = vy


def wave_current_map(top, sealevel, max_depth, drivex, drivey):
    """(curvx, curvy): the current (m/s) of each node"""
    curvx = np.zeros(top.shape, REAL)
    curvy = np.zeros(top.shape, REAL)
    if drivex.size == top.size:
        _current_map(top, REAL(sealevel), REAL(max_depth), drivex, drivey,
                     curvx, curvy)
    return curvx, curvy


@njit
def _move(top, store, count, rock, mob, mixing, cellside, duration, sealevel,
          max_depth, sed_factor, drivex, drivey):
    nx, ny = top.shape
    nsed = store.shape[2]
    zero = REAL(0.0)
    active = []
    vmax = zero
    for iy in range(ny):
        for ix in range(nx):
            dx = drivex[ix, iy]
            dy = drivey[ix, iy]
            depth = sealevel - top[ix, iy]
            if abs(dx) + abs(dy) <= 0 or depth >= REAL(2.0) * max_depth:
                continue
            active.append(iy * nx + ix)
            vx, vy = _surf_zone_current(depth, max_depth, dx, dy)
            v = abs(vx) + abs(vy)
            if v > vmax:
                vmax = v
    lost = 0.0
    gained = 0.0
    thickmax = sed_factor * vmax * duration / cellside
    if thickmax <= 0:
        return lost, gained
    nsteps = int(np.ceil(thickmax / REAL(0.1)))
    nsteps = min(max(nsteps, 5), MAX_INCREMENTS)
    coeff = sed_factor * duration / (cellside * REAL(nsteps))
    nact = len(active)
    loads = np.zeros((nact, nsed), REAL)
    vel = np.zeros((nact, 2), REAL)
    part = np.zeros(nsed, REAL)
    inflow = np.zeros(nsed, REAL)
    work = np.zeros((4, nsed))
    fastest = mob.max()
    cellarea = np.float64(cellside) * np.float64(cellside)
    ixto = np.zeros(2, np.int64)
    iyto = np.zeros(2, np.int64)
    ixfm = np.zeros(2, np.int64)
    iyfm = np.zeros(2, np.int64)
    frac = np.zeros(2, REAL)
    for inct in range(nsteps):
        loads[:, :] = zero
        for ia in range(nact):
            ix = active[ia] % nx
            iy = active[ia] // nx
            vx, vy = _surf_zone_current(sealevel - top[ix, iy], max_depth,
                                        drivex[ix, iy], drivey[ix, iy])
            vel[ia, 0] = vx
            vel[ia, 1] = vy
            thick = (abs(vx) + abs(vy)) * coeff
            if thick <= 0:
                continue
            c = active[ia]
            top[ix, iy] = top[ix, iy] - erode_column(
                store[c], count, rock[c], loads[ia], mob, thick / fastest,
                mixing, thick, STEP, work)
        for ia in range(nact):
            ix = active[ia] % nx
            iy = active[ia] // nx
            vx = vel[ia, 0]
            vy = vel[ia, 1]
            speed = abs(vx) + abs(vy)
            if speed <= 0:
                continue
            load = loads[ia]
            ixto[0] = ix + 1 if vx > 0 else ix - 1
            ixto[1] = ix
            iyto[0] = iy
            iyto[1] = iy + 1 if vy > 0 else iy - 1
            ixfm[0] = ix - 1 if vx > 0 else ix + 1
            ixfm[1] = ix
            iyfm[0] = iy
            iyfm[1] = iy - 1 if vy > 0 else iy + 1
            frac[0] = abs(vx) / speed
            frac[1] = abs(vy) / speed
            for k in range(2):
                if frac[k] <= 0:
                    continue
                for i in range(nsed):
                    part[i] = load[i] * frac[k]
                if ixfm[k] < 0 or ixfm[k] >= nx or iyfm[k] < 0 or \
                        iyfm[k] >= ny:
                    # Coming in over the edge: the same load from outside
                    for i in range(nsed):
                        inflow[i] = part[i]
                        gained += np.float64(inflow[i]) * cellarea
                    c = iy * nx + ix
                    top[ix, iy] = top[ix, iy] + lay_column(
                        store[c], count, inflow)
                ixd = ixto[k]
                iyd = iyto[k]
                if ixd < 0 or ixd >= nx or iyd < 0 or iyd >= ny:
                    for i in range(nsed):
                        lost += np.float64(part[i]) * cellarea
                    continue
                if top[ixd, iyd] >= sealevel:  # dry: stays here
                    ixd = ix
                    iyd = iy
                c = iyd * nx + ixd
                top[ixd, iyd] = top[ixd, iyd] + lay_column(
                    store[c], count, part)
    return lost, gained


def move_by_wave_currents(top, strata, cellside, timebeg, timeend,
                          sealevel, max_depth, sed_factor, drivex, drivey,
                          mobility, mixing_depth):
    """Erode and move sediment with the currents (mobility: of each sediment;
    mixing_depth: mixing layer, m); returns (lost, gained):
    the volume (m3) carried out over the grid edges and brought in"""
    nx, ny = top.shape
    duration = REAL(REAL(timeend) - REAL(timebeg))
    sed_factor = REAL(sed_factor)
    max_depth = REAL(max_depth)
    if sed_factor <= 0 or max_depth <= 0 or duration <= 0 or \
            drivex.shape != (nx, ny):
        return 0.0, 0.0
    return _move(top, strata.store, strata.count, strata.basement,
                 copy_mobility(mobility, strata.nsed, strata.ncopy),
                 float(mixing_depth), REAL(cellside), duration,
                 REAL(sealevel), max_depth, sed_factor, drivex, drivey)
