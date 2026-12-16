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
"""Threshold flow speed of coastal boulders and what it can tell.

A boulder is a rectangular prism with axes a, b, c (m; usually
a > b > c, the published data sometimes break the order), density rho_s,
resting on a bed of slope theta. The flow hits the face a c. Forces
(Nandasena et al. 2011): drag 0.5 rho_w Cd (a c) u^2, lift
0.5 rho_w Cl (a b) u^2, restraint (rho_s - rho_w) (a b c) g. With
R = 2 (rho_s/rho_w - 1) g c the threshold u^2 is (their Table 1):

  submerged or subaerial
    sliding      R (mu cos theta + sin theta) / (Cd c/b + mu Cl)
    rolling      R (cos theta + (c/b) sin theta) / (Cd c^2/b^2 + Cl)
    lifting      R cos theta / Cl
    moved at the lowest of the three
  joint bounded (only lift acts)
    lifting      R (cos theta + mu sin theta) / Cl

The older equations of Nott (2003) are kept for comparison:
  submerged      2 (rho_s/rho_w - 1) a g / (Cd a c/b^2 + Cl)
  subaerial      2 [(rho_s/rho_w - 1) a g - 2 Cm (a/b) du/dt] / (Cd a c/b^2
                 + Cl)
  joint bounded  (rho_s/rho_w - 1) a g / Cl

From speed to flow depth. Nott (2003) turned u into a "wave height" with
u^2 = N g H (N = 4 tsunami, 1 storm). Cox et al. (2020) showed that N is the
square of a Froude number fixed by assumption, that H is a flow depth, not a
wave height, and that both tsunami and storm flows span a wide range of
Froude numbers, so the conversion cannot tell a tsunami from a storm. Here
the speed is turned into the flow depth h = u^2 / (Fr^2 g) for each Froude
number given (Froude numbers are an input); Nott's wave heights are given
only on request. Cox et al. (2020) also note that Cl = 0.178 (measured on
pebbles) is likely an order of magnitude too low for boulders (1.5 to 4):
the lift coefficient is an input, and lift_sensitivity gives the speeds
for other values.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

from .physics import G

SETTINGS = ('submerged', 'subaerial', 'joint_bounded')


@dataclass
class BoulderCoefficients:
    water_density: float = 1020.0   # kg/m3
    drag: float = 1.95              # Cd
    lift: float = 0.178             # Cl
    friction: float = 0.7           # static friction mu
    inertia: float = 2.0            # Cm (Nott 2003 subaerial only)
    acceleration: float = 1.0       # du/dt, m/s2 (Nott 2003 subaerial only)


@dataclass
class Boulder:
    name: str
    a: float
    b: float
    c: float
    density: float                  # kg/m3
    setting: str = 'submerged'
    slope: float = 0.0              # degrees

    def mass(self):
        return self.a * self.b * self.c * self.density


@dataclass
class Threshold:
    sliding: float = math.nan       # m/s
    rolling: float = math.nan
    lifting: float = math.nan
    moved: float = math.nan         # lowest speed that moves the boulder
    mode: str = ''                  # how it starts to move
    nott: float = math.nan          # Nott (2003) for comparison
    extra: dict = field(default_factory=dict)


def _sqrt(x):
    return math.sqrt(x) if x >= 0 else math.nan


def threshold(bd: Boulder, k: BoulderCoefficients = BoulderCoefficients()
              ) -> Threshold:
    if bd.setting not in SETTINGS:
        raise ValueError('setting must be one of: ' + ', '.join(SETTINGS))
    if min(bd.a, bd.b, bd.c) <= 0:
        raise ValueError(f'{bd.name}: axes must be above 0')
    th = math.radians(bd.slope)
    rel = bd.density / k.water_density - 1.0
    r = 2.0 * rel * G * bd.c
    cd, cl, mu = k.drag, k.lift, k.friction
    a, b, c = bd.a, bd.b, bd.c
    t = Threshold()
    if bd.setting == 'joint_bounded':
        t.lifting = _sqrt(r * (math.cos(th) + mu * math.sin(th)) / cl)
        t.moved, t.mode = t.lifting, 'lifting'
        t.nott = _sqrt(rel * a * G / cl)
        return t
    t.sliding = _sqrt(r * (mu * math.cos(th) + math.sin(th))
                      / (cd * c / b + mu * cl))
    t.rolling = _sqrt(r * (math.cos(th) + (c / b) * math.sin(th))
                      / (cd * c * c / (b * b) + cl))
    t.lifting = _sqrt(r * math.cos(th) / cl)
    t.moved, t.mode = min((t.sliding, 'sliding'), (t.rolling, 'rolling'),
                          (t.lifting, 'lifting'))
    den = cd * a * c / (b * b) + cl
    if bd.setting == 'submerged':
        t.nott = _sqrt(2.0 * rel * a * G / den)
    else:
        t.nott = _sqrt(2.0 * (rel * a * G - 2.0 * k.inertia * (a / b)
                              * k.acceleration) / den)
    return t


def flow_depths(speed, froude_numbers):
    """Flow depth (m) at which a flow of the given speed (m/s) has each of
    the given Froude numbers: h = u^2 / (Fr^2 g)"""
    return [speed * speed / (fr * fr * G) for fr in froude_numbers]


def nott_wave_heights(speed):
    """Nott (2003) 'wave heights' (m): tsunami u^2/(4 g), storm u^2/g.
    Kept for comparison only: see Cox et al. (2020)."""
    return speed * speed / (4.0 * G), speed * speed / G


def speed_for_lift(bd: Boulder, k: BoulderCoefficients, lift):
    """Threshold speed with another lift coefficient"""
    k2 = BoulderCoefficients(**{**k.__dict__, 'lift': lift})
    return threshold(bd, k2).moved


def speed_for_friction(bd: Boulder, k: BoulderCoefficients, friction):
    """Threshold speed with another friction coefficient"""
    k2 = BoulderCoefficients(**{**k.__dict__, 'friction': friction})
    return threshold(bd, k2).moved


CASE_HEADER = ('boulder,coefficients,Cd,setting,sliding,rolling,lifting,'
               'moved,mode,rolling_if_free,nott2003')


def case_rows(bd: Boulder, k: BoulderCoefficients, lifts=(), frictions=()):
    """One row per coefficient case: the base case, then each friction and
    each lift that differs from it. rolling_if_free is the rolling speed of
    the same block lying free on the bed (after a joint-bounded block is
    quarried)."""
    cases = [(f'case 1 (Cl {k.lift:g}, mu {k.friction:g})', k)]
    cases += [(f'mu {mu:g}', BoulderCoefficients(**{**k.__dict__,
                                                   'friction': mu}))
              for mu in frictions if mu != k.friction]
    cases += [(f'Cl {cl:g}', BoulderCoefficients(**{**k.__dict__,
                                                   'lift': cl}))
              for cl in lifts if cl != k.lift]
    free = Boulder(bd.name, bd.a, bd.b, bd.c, bd.density, 'submerged',
                   bd.slope)
    rows = []
    for label, kk in cases:
        t = threshold(bd, kk)
        rows.append((bd.name, label, kk.drag, bd.setting, t.sliding,
                     t.rolling, t.lifting, t.moved, t.mode,
                     threshold(free, kk).rolling, t.nott))
    return rows
