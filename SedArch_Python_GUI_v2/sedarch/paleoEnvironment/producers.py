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
"""Producer communities: interacting populations and their production.

For each producer i at a node the population x_i (0 to 1 of the largest
population) follows

  dx_i/dt = (e_i - m_i + sum_j a_ij x_j - g_i M' - h_i C' - k_i S) x_i
            - b_i x_i^2

  e_i  = growth_rate_i * suitability_i       (Clavera-Gispert et al. 2017,
                                              eq. 6; Bitzer and Salas 2001,
                                              eq. 9)
  b_i  = crowding_i, or e_i with a full carrying capacity (a_ii = -e_i/K,
         K = 1: Clavera-Gispert et al. 2017, eq. 3)
  m_i  = death_rate_i (linear losses)
  a_ij = effect of producer j on i (+ helps, - harms; Bitzer and Salas
         2001, eqs. 10-12, with a_ij = -f_ij)
  M'   = lime mud production rate at the node (m/ka; eq. 14), g_i its harm
  C'   = clastic deposition rate at the node (m/ka; eq. 17), h_i its harm
  k_i S = sum over the sediments of the harm of each times its
         suspended concentration (kg/m3; Gratacós et al. 2009, eq. 4)

The suitability is the minimum (or the product) of trapezoid factors of
the environment (Clavera-Gispert et al. 2017, eqs. 4-5 and Fig. 4); the
light factor is exp(-k z) at the depth z of the moment, k the
attenuation of the node (fields.py). The
production is production_i x_i (m/ka; Bitzer and Salas 2001, eq. 13) and
the lime mud mud_production_i x_i (eq. 14). A population falls to its
seed value when the node is above sea level (Bitzer and Salas 2001) or
the clastic rate is above its critical rate (Gratacós thesis, section
3.5), so that it can come back later. Between those, a population may
fall below its seed (it dies out under strong competition).

Sub-steps: over a sub-step h the linear rate r_i (everything but the
crowding) is held, and the logistic equation dx/dt = r x - b x^2 is
solved exactly:

  x(h) = x e^(r h) / (1 + b x (e^(r h) - 1) / r)

which keeps x positive and stable at any h. The rates are taken at the
middle of the sub-step (from a half step with the rates of its start),
which makes the step second order (exponential midpoint). h is chosen so
that no population above 0.01 changes by more than 5 % and no more than
0.1 m is laid down in one sub-step. The deposit never builds above sea level
(depth 0); the rate of keep-up is the rate at which the space grows.
"""

from __future__ import annotations

import math

import numpy as np

from .._jit import njit

MINIMUM, PRODUCT = 0, 1
COMBINES = {'minimum': MINIMUM, 'product': PRODUCT}

# Factors of the environment (columns of the factor table)
DEPTH, SLOPE, ENERGY, CLASTIC, LIGHT, TEMPERATURE, SALINITY, NUTRIENTS, \
    SUSPENDED, SPEED, OXYGEN = range(11)
FACTOR_KEYS = ('depth', 'slope', 'wave_energy', 'clastic_rate', 'light',
               'temperature', 'salinity', 'nutrients', 'suspended',
               'flow_speed', 'oxygen')
NF = len(FACTOR_KEYS)

MAX_CHANGE = 0.05      # largest relative change of a population (> 0.01)
MAX_DEPOSIT = 0.1      # m laid down in one sub-step at most
MIN_SHARE = 1e-7       # smallest sub-step, as a share of the step


@njit
def trapezoid(v, a, b, c, d):
    """0 below a and above d, 1 from b to c, linear between"""
    if v < a or v > d:
        return 0.0
    if v < b:
        return (v - a) / (b - a)
    if v <= c:
        return 1.0
    return (d - v) / (d - c)


@njit
def _suitability(i, depth, env, has, trap, combine):
    """Suitability of producer i at depth with the other factors env"""
    f = trapezoid(depth, trap[i, DEPTH, 0], trap[i, DEPTH, 1],
                  trap[i, DEPTH, 2], trap[i, DEPTH, 3])
    for k in range(1, env.shape[0]):
        if has[i, k]:
            v = math.exp(-env[k] * max(depth, 0.0)) if k == LIGHT else env[k]
            g = trapezoid(v, trap[i, k, 0], trap[i, k, 1],
                          trap[i, k, 2], trap[i, k, 3])
            if combine == MINIMUM:
                f = min(f, g)
            else:
                f = f * g
    return f


@njit
def _logistic(x, r, b, h):
    """x after h of dx/dt = r x - b x^2 (r held)"""
    rh = r * h
    if abs(rh) < 1e-9:
        return x / (1.0 + b * x * h)
    e = math.exp(rh) if rh < 700.0 else math.exp(700.0)
    return x * e / (1.0 + b * x * (e - 1.0) / r)


@njit
def _rates(x, z, env, growth, crowding, full, death, production,
           mud_production, mud_harm, clastic_harm, extra, clastic,
           effect, has, trap, combine, r, b):
    """Linear rates r and crowding b of the populations x at depth z;
    returns the rate of deposition (m/ka)"""
    npr = x.shape[0]
    mrate = 0.0
    for i in range(npr):
        mrate += mud_production[i] * x[i]
    prate = mrate
    for i in range(npr):
        e = growth[i] * _suitability(i, z, env, has, trap, combine)
        b[i] = e if full[i] else crowding[i]
        ri = e - death[i] - mud_harm[i] * mrate - clastic_harm[i] * clastic \
            - extra[i]
        for j in range(npr):
            if j != i:
                ri += effect[i, j] * x[j]
        r[i] = ri
        prate += production[i] * x[i]
    return prate


@njit
def advance(x, depth, deepen, envs, duration, growth, crowding, full, death,
            production, mud_production, mud_harm, clastic_harm, harm,
            critical, seed, trap, has, effect, combine, produced, mud,
            suit_out):
    """Advance the populations x (n, np) over duration (ka) at every node.

    depth (n) m below sea level at the start; deepen (n) m/ka the rate at
    which the space grows (sea-level rise, subsidence) besides the
    production; envs (n, NF) the factors (column DEPTH unused; LIGHT the
    attenuation, 1/m; CLASTIC also the harm, m/ka); harm (n, np) the loss
    rate (1/ka) of each producer by the suspended sediment. produced
    (n, np) and mud (n) receive the thickness laid down (m), suit_out
    (n, np) the suitability at the end. The depth is returned at the
    end, in depth. Returns the number of sub-steps of the node that
    needed the most."""
    n, npr = x.shape
    env = np.zeros(envs.shape[1])
    r = np.zeros(npr)
    b = np.zeros(npr)
    xn = np.zeros(npr)
    xm = np.zeros(npr)
    most = 0
    hmin = duration * MIN_SHARE
    for c in range(n):
        for k in range(envs.shape[1]):
            env[k] = envs[c, k]
        cl = env[CLASTIC]
        z = depth[c]
        t = 0.0
        count = 0
        while t < duration:
            rest = duration - t
            if z < 0.0:  # above sea level: populations at their seed
                for i in range(npr):
                    x[c, i] = seed[i]
                if deepen[c] <= 0.0:
                    z = z + deepen[c] * rest
                    t = duration
                    break
                h = min(rest, -z / deepen[c] + hmin)
                z = z + deepen[c] * h
                t += h
                count += 1
                continue
            for i in range(npr):
                if critical[i] > 0.0 and cl > critical[i]:
                    x[c, i] = seed[i]
                xm[i] = x[c, i]
            prate = _rates(xm, z, env, growth, crowding, full, death,
                           production, mud_production, mud_harm,
                           clastic_harm, harm[c], cl, effect, has, trap,
                           combine, r, b)
            h = rest
            for i in range(npr):
                if x[c, i] > 0.01:
                    rate = abs(r[i] - b[i] * x[c, i])
                    if rate * h > MAX_CHANGE:
                        h = MAX_CHANGE / rate
            if prate * h > MAX_DEPOSIT:
                h = MAX_DEPOSIT / prate
            if h < hmin:
                h = hmin
            if h > rest:
                h = rest
            for i in range(npr):  # half step, then the rates there
                xm[i] = _logistic(x[c, i], r[i], b[i], 0.5 * h)
            _rates(xm, max(z + (deepen[c] - prate) * 0.5 * h, 0.0), env,
                   growth, crowding, full, death, production, mud_production,
                   mud_harm, clastic_harm, harm[c], cl, effect, has, trap,
                   combine, r, b)
            lay = 0.0
            for i in range(npr):
                xn[i] = _logistic(x[c, i], r[i], b[i], h)
                lay += (production[i] + mud_production[i]) * \
                    0.5 * (x[c, i] + xn[i]) * h
            room = z + deepen[c] * h
            share = 1.0
            if lay > room and lay > 0.0:  # never above sea level
                share = max(room, 0.0) / lay
            for i in range(npr):
                produced[c, i] += share * production[i] * \
                    0.5 * (x[c, i] + xn[i]) * h
                mud[c] += share * mud_production[i] * \
                    0.5 * (x[c, i] + xn[i]) * h
                x[c, i] = xn[i]
            z = room - share * lay
            if share < 1.0:
                z = max(z, 0.0)
            t += h
            count += 1
        depth[c] = z
        for i in range(npr):
            suit_out[c, i] = _suitability(i, max(z, -1.0), env, has, trap,
                                          combine) if z >= 0.0 else 0.0
        if count > most:
            most = count
    return most
