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
"""Light-driven carbonate production (Bosscher and Schlager 1992).

A factory may instead follow a bell of depth or a table of factors at
depth knots, linear between them and flat beyond (profile "table", for a
measured profile; CarboKitten's interpolated production).

A benthic factory grows P(w) = g tanh(I e^(-k w) / I_k) at water depth
w > 0 and nothing above sea level (Hidding et al. 2026, eq. 3); a pelagic
factory grows g times the integral of tanh(I e^(-k z) / I_k) from the
surface to the bed. The sea floor of a node follows
d(eta)/dt = sum of the P_f of the factories that grow there, with the
sea level linear over the step; the ODE is integrated by fourth-order
Runge-Kutta with sub-steps short enough that no node grows more than
MAX_RISE in one of them, and the floor is never built above sea level.
"""

from __future__ import annotations

import math

import numpy as np

from .._jit import njit

MAX_RISE = 0.05   # m of growth per sub-step at the most
TABLE = 4001      # samples of the pelagic depth integral


def benthic_rate(depth, max_rate, extinction, saturation, insolation):
    """P (m/ka) at water depth (m), numpy"""
    w = np.asarray(depth, np.float64)
    p = max_rate * np.tanh(insolation * np.exp(-extinction *
                                               np.maximum(w, 0.0)) /
                           saturation)
    return np.where(w > 0, p, 0.0)


def pelagic_table(extinction, saturation, insolation):
    """(depth step, integral) of tanh(I e^(-k z) / I_k) from 0 to
    z = i x step, to where the integrand is below 1e-12 (beyond: the last
    value). With k = 0 the integral is z tanh(I / I_k)."""
    a = insolation / saturation
    if a <= 0:
        return 1.0, np.zeros(TABLE)
    if extinction <= 0:
        return -1.0, np.full(TABLE, math.tanh(a))  # slope per m
    zmax = max(math.log(max(a, 1e-300) / 1e-12), 1.0) / extinction
    z = np.linspace(0.0, zmax, TABLE)
    f = np.tanh(a * np.exp(-extinction * z))
    cum = np.concatenate(([0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) *
                                           np.diff(z))))
    return z[1] - z[0], cum


def bell_rate(depth, max_rate, peak_depth, width, sharpness):
    """P (m/ka) of the bell profile, numpy"""
    w = np.asarray(depth, np.float64)
    p = max_rate / (1.0 + np.abs((w - peak_depth) / width) **
                    (2.0 * sharpness))
    return np.where(w > 0, p, 0.0)


def table_rate(depth, max_rate, knots):
    """P (m/ka) of the depth table: max_rate times the factor linear
    between the knots (depth, factor) and flat beyond them, numpy"""
    w = np.asarray(depth, np.float64)
    p = max_rate * np.interp(w, knots[:, 0], knots[:, 1])
    return np.where(w > 0, p, 0.0)


def profile_rate(f, depth, insolation):
    """P (m/ka) of a benthic factory at water depth (m) by its profile,
    numpy"""
    if f.profile == 'bell':
        return bell_rate(depth, f.max_rate, f.peak_depth, f.width,
                         f.sharpness)
    if f.profile == 'table':
        return table_rate(depth, f.max_rate, f.depth_table)
    return benthic_rate(depth, f.max_rate, f.extinction, f.saturation,
                        insolation)


def table_row(f):
    """The depth table of f packed into a row of the rate table: the
    number of knots K, then K depths, then K factors"""
    row = np.zeros(TABLE)
    k = f.depth_table.shape[0]
    row[0] = k
    row[1:1 + k] = f.depth_table[:, 0]
    row[1 + k:1 + 2 * k] = f.depth_table[:, 1]
    return row


def shape_array(factories):
    """(nf, 4): profile (0 light, 1 bell, 2 table), peak depth, width,
    sharpness"""
    code = {'light': 0.0, 'bell': 1.0, 'table': 2.0}
    return np.array([[code[f.profile], f.peak_depth,
                      f.width, f.sharpness] for f in factories], np.float64)


@njit
def _rate(w, f, max_rate, extinction, saturation, insolation, pelagic,
          dz, table, shape):
    if w <= 0.0:
        return 0.0
    if shape[f, 0] > 1.5:   # depth table packed by table_row
        k = int(table[f, 0])
        if w <= table[f, 1]:
            return max_rate[f] * table[f, 1 + k]
        for i in range(1, k):
            d1 = table[f, 1 + i]
            if w <= d1:
                d0 = table[f, i]
                a = (w - d0) / (d1 - d0)
                return max_rate[f] * ((1.0 - a) * table[f, k + i] +
                                      a * table[f, k + i + 1])
        return max_rate[f] * table[f, 2 * k]
    if shape[f, 0] > 0.5:
        return max_rate[f] / (1.0 + abs((w - shape[f, 1]) / shape[f, 2]) **
                              (2.0 * shape[f, 3]))
    if pelagic[f]:
        if dz[f] < 0.0:  # no extinction
            return max_rate[f] * table[f, 0] * w
        x = w / dz[f]
        n = table.shape[1]
        if x >= n - 1:
            return max_rate[f] * table[f, n - 1]
        i = int(x)
        a = x - i
        return max_rate[f] * ((1.0 - a) * table[f, i] + a * table[f, i + 1])
    return max_rate[f] * math.tanh(insolation * math.exp(-extinction[f] * w)
                                   / saturation[f])


@njit
def _total(w, grows, c, max_rate, extinction, saturation, insolation,
           pelagic, dz, table, shape, out):
    s = 0.0
    for f in range(max_rate.shape[0]):
        if grows[c, f] > 0:
            r = grows[c, f] * _rate(w, f, max_rate, extinction, saturation,
                                    insolation, pelagic, dz, table, shape)
        else:
            r = 0.0
        out[f] = r
        s += r
    return s


@njit
def _wet(w, wet):
    """water depth for the rates: with wet >= 0 a node up to wet m above
    the sea counts as just under it"""
    if wet >= 0.0 and w < WET_DEPTH and w >= -wet:
        return WET_DEPTH
    return w


WET_DEPTH = 1e-6


@njit
def _stage(eta, rise, sea, wet):
    """floor of a Runge-Kutta stage: eta + rise; with wet >= 0 (a bank
    kept at sea level makes and sheds) not above the sea level of the
    stage or the floor itself, so the stages of a capped node grow at
    the rate just under the sea instead of none"""
    if wet >= 0.0:
        return min(eta + rise, max(eta, sea))
    return eta + rise


@njit
def grow(top, sea_begin, sea_end, duration, grows, max_rate, extinction,
         saturation, insolation, pelagic, dz, table, shape, produced):
    """Integrate the growth of every node over a step of duration ka.
    top (n) floor at the start; grows (n, nf): factor on the rate of
    factory f at node c (0: it does not grow there); shape (nf, 4) of
    shape_array; produced (n, nf) out: m laid by each factory. Returns the
    most sub-steps a node needed."""
    excess = np.zeros(produced.shape)
    return grow_shed(top, sea_begin, sea_end, duration, grows, max_rate,
                     extinction, saturation, insolation, pelagic, dz, table,
                     shape, produced, excess, -1.0)


@njit
def grow_shed(top, sea_begin, sea_end, duration, grows, max_rate,
              extinction, saturation, insolation, pelagic, dz, table, shape,
              produced, excess, wet):
    """grow, and excess (n, nf) out: m each factory made beyond the room
    under sea level (what grow drops; shed_excess carries it away). wet
    >= 0: a node no more than wet m above the sea level of the step grows
    too (a bank kept at sea level makes and sheds); wet < 0: as grow"""
    n = top.shape[0]
    nf = max_rate.shape[0]
    most = 0
    k1 = np.zeros(nf)
    k2 = np.zeros(nf)
    k3 = np.zeros(nf)
    k4 = np.zeros(nf)
    for c in range(n):
        for f in range(nf):
            produced[c, f] = 0.0
            excess[c, f] = 0.0
        if wet < 0.0:
            if sea_begin <= top[c] and sea_end <= top[c]:
                continue
        elif top[c] - sea_begin > wet and top[c] - sea_end > wet:
            continue
        # the largest rate of the step: benthic at most max_rate, pelagic
        # at the deepest water of the step (the bell is at most max_rate)
        wmax = max(sea_begin, sea_end) - top[c]
        top_rate = 0.0
        for f in range(nf):
            if grows[c, f] > 0:
                if pelagic[f]:
                    top_rate += grows[c, f] * _rate(
                        wmax, f, max_rate, extinction, saturation,
                        insolation, pelagic, dz, table, shape)
                else:
                    top_rate += grows[c, f] * max_rate[f]
        if top_rate <= 0.0:
            continue
        m = int(math.ceil(top_rate * duration / MAX_RISE))
        if m < 1:
            m = 1
        if m > most:
            most = m
        h = duration / m
        eta = top[c]
        for j in range(m):
            t0 = j * h / duration
            s0 = sea_begin + (sea_end - sea_begin) * t0
            sm = sea_begin + (sea_end - sea_begin) * (t0 + 0.5 * h / duration)
            s1 = sea_begin + (sea_end - sea_begin) * (t0 + h / duration)
            w1 = _wet(s0 - eta, wet)
            r1 = _total(w1, grows, c, max_rate, extinction, saturation,
                        insolation, pelagic, dz, table, shape, k1)
            w2 = _wet(sm - _stage(eta, 0.5 * h * r1, sm, wet), wet)
            r2 = _total(w2, grows, c, max_rate,
                        extinction, saturation, insolation, pelagic, dz,
                        table, shape, k2)
            w3 = _wet(sm - _stage(eta, 0.5 * h * r2, sm, wet), wet)
            r3 = _total(w3, grows, c, max_rate,
                        extinction, saturation, insolation, pelagic, dz,
                        table, shape, k3)
            w4 = _wet(s1 - _stage(eta, h * r3, s1, wet), wet)
            r4 = _total(w4, grows, c, max_rate, extinction,
                        saturation, insolation, pelagic, dz, table, shape, k4)
            d = h * (r1 + 2.0 * r2 + 2.0 * r3 + r4) / 6.0
            room = s1 - eta
            share = 1.0
            if d > room:
                share = max(room, 0.0) / d if d > 0 else 0.0
                d = max(room, 0.0)
            if share < 1.0:
                for f in range(nf):
                    excess[c, f] += (1.0 - share) * h * (
                        k1[f] + 2.0 * k2[f] + 2.0 * k3[f] + k4[f]) / 6.0
            if d <= 0.0:
                continue
            for f in range(nf):
                produced[c, f] += share * h * (k1[f] + 2.0 * k2[f] +
                                               2.0 * k3[f] + k4[f]) / 6.0
            eta += d
    return most
