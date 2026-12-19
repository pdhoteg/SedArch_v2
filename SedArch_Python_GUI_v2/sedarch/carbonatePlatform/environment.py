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
"""The setting of the carbonate platform: siliciclastic input, the
carbonate supply of the water and soil on exposed tops.

Siliciclastic input (clastic_tolerance of a factory). The siliciclastic
sediment that SedArch's own processes (rivers, dispersion, slope failure,
...) laid at a node since the platform's last step, divided by the time,
is the clastic accumulation rate r (m/ka); a factory makes
max(0, 1 - r / tolerance) of what it would. Corals and other producers are
harmed by the rate at which mud buries them and clouds their water
(Rogers 1990; Woolfe and Larcombe 1999), so the rule uses the rate, and
the result does not depend on the time step.

Water quality (suspended_sediment_response, temperature_response,
salinity_response, nutrient_response of a factory). The fields that
[paleoEnvironment] works out over the step (ENV_SUSPENDED, ENV_TEMPERATURE,
ENV_SALINITY, ENV_NUTRIENTS) scale a factory's production by the factor
its table gives at the node, linear between the values and flat beyond;
the factors of several tables multiply. Published limits for reef corals:
suspended sediment over about 10 mg/L harms them (Rogers 1990), they grow
from about 18 to 30-34 degrees C and from about 32 to 40-45 psu (Kleypas
et al. 1999), and nutrients favour heterotrophs over them (Hallock and
Schlager 1986).

Carbonate supply (supply_mixing). Water from the open sea brings the
carbonate the factories precipitate; on a platform top it is used up as
it is mixed in (Broecker and Takahashi 1966; Demicco and Hardie 2002).
With c the share of the open-sea excess left in the water (1 in the open
sea), the depth-integrated budget at steady state is

    e K div(w grad c) = P c,

K the mixing (m2/ka), w the water depth, e the sediment a metre of open-sea
water gives (supply_yield) and P the rate the factories would make (m/ka).
Each step it is solved on the wet nodes with c = 1 where the water is
deeper than open_sea_depth; dry nodes and closed edges pass nothing, so
what is made equals what is mixed in. The factories then make c of what
they would.

Soil (soil_rate, soil_sediment, soil_depth). On a node above sea level the
platform's sediment within soil_depth of the top is altered to the soil
class at soil_rate (m/ka), from the top down; the volume stays, so no
sediment is made. The layers already written to the result keep the
make-up they were laid with; the map CARB_SOIL holds the thickness (m)
altered so far.
"""

from __future__ import annotations

import numpy as np
from numba import njit


SECONDS_PER_KA = 3.15576e10


def class_total(sed, nlay, mask):
    """Thickness (m) of the classes in mask in each column"""
    n = sed.shape[0]
    out = np.zeros(n)
    if n == 0 or sed.shape[1] == 0:
        return out
    k = np.arange(sed.shape[1])[None, :] < nlay[:, None]
    return (sed[:, :, mask].sum(axis=2) * k).sum(axis=1).astype(np.float64)


def clastic_factor(rate, tolerance):
    """Share of the production left under a clastic accumulation rate
    (m/ka): 1 - rate / tolerance, from 0 to 1"""
    return np.clip(1.0 - rate / tolerance, 0.0, 1.0)


def response_factor(value, table):
    """Factor of a water-quality table (k, 2) [value, factor] at value:
    linear between the knots, flat beyond them"""
    return np.interp(value, table[:, 0], table[:, 1])


def supply_share(depth, made, cellside, mixing, yield_, open_depth,
                 wrap=(False, False)):
    """Share c (n,) of the open-sea carbonate left in the water at each
    node (column order of the grid, x fastest) at steady state with the
    production rate made (m/ka); depth (nx, ny) is the water depth (m),
    mixing K in m2/s. Dry nodes get 0."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve
    nx, ny = depth.shape
    w = np.maximum(np.asarray(depth, np.float64), 0.0)
    wet = w > 0.0
    n = nx * ny
    idx = np.arange(n).reshape((nx, ny), order='F')
    a = yield_ * mixing * SECONDS_PER_KA / cellside ** 2   # 1/ka per m
    rows, cols, vals = [], [], []
    diag = np.asarray(made, np.float64).ravel().copy()   # (n,)
    for axis in (0, 1):
        m = depth.shape[axis]
        if m < 2:
            continue
        if wrap[axis]:
            j = np.roll(idx, -1, axis=axis)
            wj = np.roll(w, -1, axis=axis)
            i, wi = idx, w
        else:
            sl0 = [slice(None)] * 2
            sl1 = [slice(None)] * 2
            sl0[axis] = slice(0, m - 1)
            sl1[axis] = slice(1, m)
            i, wi = idx[tuple(sl0)], w[tuple(sl0)]
            j, wj = idx[tuple(sl1)], w[tuple(sl1)]
        g = np.where((wi > 0) & (wj > 0), a * 0.5 * (wi + wj), 0.0)
        g, i, j = g.ravel(), i.ravel(), j.ravel()
        k = g > 0
        g, i, j = g[k], i[k], j[k]
        rows += [i, j]
        cols += [j, i]
        vals += [-g, -g]
        np.add.at(diag, i, g)
        np.add.at(diag, j, g)
    d = diag
    fixed = (w >= open_depth).ravel(order='F')
    free = wet.ravel(order='F') & ~fixed
    c = np.where(fixed, 1.0, 0.0)
    if not free.any():
        return c
    r = np.concatenate(rows) if rows else np.zeros(0, np.int64)
    q = np.concatenate(cols) if cols else np.zeros(0, np.int64)
    v = np.concatenate(vals) if vals else np.zeros(0)
    # The open-sea nodes go to the right-hand side
    b = np.zeros(n)
    k = free[r] & fixed[q]
    np.add.at(b, r[k], -v[k])
    k = free[r] & free[q]
    pos = -np.ones(n, np.int64)
    pos[free] = np.arange(int(free.sum()))
    m = int(free.sum())
    # A small floor keeps a closed wet area (no open sea, no production)
    # solvable: it gets c = 0
    dd = d[free] + 1e-12 * max(float(d[free].max()), 1e-30)
    A = coo_matrix((np.concatenate([v[k], dd]),
                    (np.concatenate([pos[r[k]], np.arange(m)]),
                     np.concatenate([pos[q[k]], np.arange(m)]))),
                   shape=(m, m)).tocsr()
    c[free] = np.clip(spsolve(A, b[free]), 0.0, 1.0)
    return c


@njit(cache=True)
def alter_to_soil(sed, nlay, carb, soil, dry, amount, depth):
    """Turns the classes carb (bool, nsed) of the top depth (m) of each dry
    column into class soil, at most amount (m) a column, from the top
    down; returns the volume altered per column (m)"""
    n = sed.shape[0]
    nsed = sed.shape[2]
    out = np.zeros(n)
    for c in range(n):
        if not dry[c]:
            continue
        left = amount
        above = 0.0
        for L in range(nlay[c] - 1, -1, -1):
            if left <= 0.0 or above >= depth:
                break
            thick = 0.0
            cb = 0.0
            for i in range(nsed):
                thick += sed[c, L, i]
                if carb[i]:
                    cb += sed[c, L, i]
            if thick <= 0.0:
                continue
            reach = min(1.0, (depth - above) / thick)
            take = min(left, cb * reach)
            if take > 0.0:
                f = take / cb
                for i in range(nsed):
                    if carb[i]:
                        x = sed[c, L, i] * f
                        sed[c, L, i] -= x
                        sed[c, L, soil] += x
                left -= take
                out[c] += take
            above += thick
    return out
