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
"""Fuzzy-logic growth rules (Nordlund 1999, Computers & Geosciences 25,
449-456).

A fuzzy set gives every value of a variable a degree of membership from
0 to 1 (a piecewise-linear membership function). A rule "if A and B and
not C then G" is as true as the least true of its conditions ("not"
takes 1 - membership); its conclusion G, a set of growth rates, is scaled
by that truth. The scaled conclusions of all the rules of a growth group
are laid over each other (their maximum) and the growth rate is the
centroid of the area under the result. No rule true at all: no growth.

Variables: water_depth (m, positive under water), wave_energy (the wave
energy map), clastic_rate (m/ka, the turbidity map: sediment that is not
grown building up nearby), slope (degrees), and growth (m/ka) for the
conclusions.
"""

from __future__ import annotations

import numpy as np

VARIABLES = ('water_depth', 'wave_energy', 'clastic_rate', 'slope',
             'growth')
SAMPLES = 401  # points of the growth axis for the centroid


def membership(points, values):
    """Degree of membership of values in the set (points: (x, y) rows,
    x increasing; beyond the ends the end degrees hold)"""
    p = np.asarray(points, float)
    return np.interp(np.asarray(values, float), p[:, 0], p[:, 1])


def slope_degrees(top, cellside):
    gx, gy = np.gradient(np.asarray(top, float), float(cellside))
    return np.degrees(np.arctan(np.hypot(gx, gy)))


def infer(sets, rules, inputs, chunk=4096):
    """Growth rate (m/ka) of the nodes.

    sets: {name: (variable, points)}; rules: list of (conditions, then)
    with conditions a list of (name, negated); inputs: {variable: array}
    (all the same shape)."""
    shape = next(iter(inputs.values())).shape
    flat = {k: np.asarray(v, float).ravel() for k, v in inputs.items()}
    n = int(np.prod(shape))
    outs = [sets[then][1] for _, then in rules]
    lo = min(float(np.min(np.asarray(p)[:, 0])) for p in outs)
    hi = max(float(np.max(np.asarray(p)[:, 0])) for p in outs)
    axis = np.linspace(lo, hi, SAMPLES)
    mu_outs = [membership(sets[then][1], axis) for _, then in rules]
    w = np.ones(SAMPLES)  # trapezoid rule
    w[0] = w[-1] = 0.5
    rate = np.zeros(n)
    for a in range(0, n, chunk):
        b = min(a + chunk, n)
        agg = np.zeros((b - a, SAMPLES))
        for (conds, then), mu_out in zip(rules, mu_outs):
            truth = np.ones(b - a)
            for name, neg in conds:
                var, pts = sets[name]
                mu = membership(pts, flat[var][a:b])
                truth = np.minimum(truth, 1.0 - mu if neg else mu)
            np.maximum(agg, truth[:, None] * mu_out, out=agg)
        area = agg @ w
        with np.errstate(invalid='ignore', divide='ignore'):
            rate[a:b] = np.where(area > 0, (agg @ (w * axis)) / area, 0.0)
    return rate.reshape(shape)
