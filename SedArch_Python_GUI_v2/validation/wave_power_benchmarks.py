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
"""Benchmarks of the waves averaged over a model step
(processes/wave_power.py, [wave_fronts] transport = "average").

  python3 validation/wave_power_benchmarks.py [--no-numba] [--only N,N]

 1. Power: spent = came in - left over the grid edges; the energy map does
    not depend on the size of the cells.
 2. Friction alone on a flat bed of one depth: within 1 % of a fine-step
    integration of eqs. 2 and 3 written out here.
 3. Plane beach of 1:50: Hrms is 0.42 h in the surf zone, never more.
 4. Friction factor of the reef flat of Lowe et al. (2005, table 3, mean
    of the reef flat: u_bm,r 0.27 m/s, omega_r 1.00 1/s, k_w 0.16 m):
    f_w = 0.28 +- 0.04.
 5. Beach of 1:10: S = 1.86 Hb tan(beta), so 0.186 m for Hb = 1 m.
 6. Eq. 8 by hand for sand of 0.2 mm at u_b = 0.5 m/s.
 7. Mass of each size; no cell above the sea gains sediment from the waves;
    no bed below the sea rises above it; no layer below 0.
 8. Mirrored and turned maps give the mirrored and turned energy and bed,
    with sand and with sand and silt.
 9. Strong waves (Hs 6 m), steps of 2 ka: no NaN, no layer below 0, mass.
10. Thin cover under a large K: a flat muddy bed under 1 m waves is no
    rougher after one call, and the bed with the outflow limit at 64 times S
    is within 5 cm of that at 16 times S (ASSUMED).
11. Plain coast that starts on bare rock, cells of 25, 50 and 200 m: in no
    step does a cell stand out by more than S; the bed after step 1 and
    after a later step is within 3 S of the same step cut into 400 equal
    parts; each sediment balances exactly; mirrored and turned coasts give
    the mirrored and turned bed; a sub-step that no halving repairs stops.
12. Whole runs: sed_factor 0 leaves the bed of the run without waves;
    sed_factor 1 is the default; factor 2 doubles the height; roughness;
    keys of the run file.
13. Speed: examples 05, 22 and 49, two at a time, within 1.5 times the
    times of the rule this one replaced (taken on the same computer, two at
    a time, numba's cache filled: 40.7, 5.0, 50.3 and 50.1 s). Takes about 3
    minutes; run it a second time if numba compiled the code.
"""

from __future__ import annotations

import argparse
import math
import os
import subprocess
import sys
import tempfile
import time
from types import SimpleNamespace

import numpy as np

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
sys.path.insert(0, ROOT)
if '--no-numba' in sys.argv:
    sys.modules['numba'] = None  # import numba then fails

from sedarch._jit import HAVE_NUMBA  # noqa: E402
from sedarch.config import read_run  # noqa: E402
from sedarch.core.curves import Curve  # noqa: E402
from sedarch.core.strata import Strata  # noqa: E402
from sedarch.errors import InputError  # noqa: E402
from sedarch.numerics import REAL  # noqa: E402
from sedarch.processes import wave_power as W  # noqa: E402

failures = 0
DX = 100.0
DIAMETERS = np.array([0.5, 0.2, 0.05])  # mm
G, RHO, RHO_S, NU = 9.81, 1025.0, 2650.0, 1.0e-6


def check(ok, text):
    global failures
    failures += not ok
    print(f'  {"ok  " if ok else "FAIL"}   {text}')


def below(value, most, text):
    check(value <= most, f'{text}: {value:.2e} (limit {most:.0e})')


def group(azimuths, amplitude=0.75, period=8.0, factor=1.0, sed_factor=1.0):
    """Sources of Hs = 2 x amplitude"""
    return SimpleNamespace(
        factor=factor, sed_factor=sed_factor, time_curve=Curve(),
        sources=np.array([(a, amplitude, period) for a in azimuths], float).T)


def bed(top, thickness, fractions=(0.2, 0.4, 0.4), rock=(0.5, 0.3, 0.2)):
    s = Strata(*top.shape, np.array(rock), 1)
    s.open_layer()
    s.lay(np.asarray((thickness * np.ones(top.shape))[:, :, None] *
                     np.array(fractions), REAL))
    s.open_layer()
    return np.array(top, REAL), s


def seabeds():
    x, y = np.meshgrid(np.arange(60) * DX, np.arange(48) * DX, indexing='ij')
    r = np.random.default_rng(1)
    return {
        'uneven coast': 8 - 0.012 * x + 3 * np.cos(y / 900 + 0.4) *
        np.exp(-((x - 1200) / 1500) ** 2),
        'island': -25 + 32 * np.exp(-((x - 3000) ** 2 + (y - 2100) ** 2) /
                                    700 ** 2),
        'rough': -10 + 8 * r.random(x.shape) - 0.003 * x +
        18 * np.exp(-x / 800)}


def steps(top, s, groups, n=5, watch=None, diameters=DIAMETERS):
    """n steps of 2 ka as the model takes them; returns (energy of the
    first, thickness moved, most sub-steps). watch(before, after) is called
    after every step with the surfaces"""
    first, moved, most = None, 0.0, 0
    w, p = W.sediment_constants(diameters)
    for k in range(n):
        before = top.astype(float)
        ks = W.median_roughness(s, diameters, 0.1)
        out = W.wave_power(top, DX, 0.0, 0.0, groups, ks)
        first = out['energy'] if first is None else first
        m, used = W.carry_by_waves(
            top, s, DX, 2.0 * k, 2.0 * k + 2,
            W.transport_rates(out['u3'], out['u5'], w, p),
            W.bed_in_motion(out['surf'], 0.1))
        moved, most = moved + m, max(most, used)
        if watch:
            watch(before, top.astype(float))
    return first, moved, most


def power():
    worst = 0.0
    for name, z in seabeds().items():
        for az in (90, 125, 60, 270):
            p = W.wave_power(z, DX, 0.0, 0.0, [group([az])])
            spent = p['energy'].sum() / W.REFERENCE_LENGTH * DX ** 2
            if p['came'] > 0:
                worst = max(worst, abs(spent - p['came'] + p['left']) /
                            p['came'])
    below(worst, 1e-6, 'power spent against came - left, over came')
    maps = {}
    for dx in (100.0, 50.0):
        z = np.full((int(4000 / dx), 6), -8.0)
        z[:int(1000 / dx)] = 5.0
        maps[dx] = W.wave_power(z, dx, 0.0, 0.0, [group([90])])['energy']
    a, b = maps[100.0][20, 3], maps[50.0][40:42, 3].mean()
    below(abs(a / b - 1), 1e-3, 'energy on a floor of 8 m, cells of 100 and '
          '50 m')


def wavenumber(h, period):
    """omega^2 = g k tanh(k h) by Newton's method"""
    omega = 2 * math.pi / period
    k = omega ** 2 / G / math.sqrt(math.tanh(omega ** 2 * h / G))
    for _ in range(50):
        f = G * k * math.tanh(k * h) - omega ** 2
        k -= f / (G * math.tanh(k * h) + G * k * h / math.cosh(k * h) ** 2)
    return k


def friction_alone():
    h, period, hs, ks = 5.0, 8.0, 1.0, 2.5 * 0.25e-3
    k = wavenumber(h, period)
    omega = 2 * math.pi / period
    cg = 0.5 * omega / k * (1 + 2 * k * h / math.sinh(2 * k * h))
    f = RHO * G ** 2 * hs ** 2 * period / (64 * math.pi)  # Deep water
    n = 60000  # Steps of 0.1 m
    ds = 6000.0 / n
    hand = [f]
    for i in range(n):
        def df(f):
            hrms = math.sqrt(8 * f / (RHO * G * cg))
            ub = math.pi * hrms / (period * math.sinh(k * h))
            a = ub * period / (2 * math.pi)
            r = a / ks  # Swart (1974), Soulsby (1997) eq. 60
            fw = 0.00251 * math.exp(5.21 * r ** -0.19) if r > 1.57 else 0.3
            return RHO * fw * ub ** 3 / 4
        f -= ds * df(f - 0.5 * ds * df(f))  # Midpoint rule
        if (i + 1) % 1000 == 0:
            hand.append(f)
    hand = np.array(hand)  # Every 100 m
    z = np.full((60, 5), -h)
    out = W.spend_power(z, DX, 0.0, 90, hs, period, ks)
    got = out['out'][::-1, 2]  # The waves come from the east
    want = hand[1:61]
    below(np.abs(got / want - 1).max(), 0.01, 'power where the waves leave '
          'each cell over 6 km of 5 m water, against the fine integration')
    check(not out['broke'].any(), f'no breaking; power falls from '
          f'{hand[0]:.0f} to {hand[60]:.0f} W/m')


def plane_beach():
    x = np.arange(80) * 25.0
    z = (-20 + x / 50.0)[:, None] * np.ones((80, 5))  # Shore at 1000 m
    out = W.spend_power(z, 25.0, 0.0, 270, 3.0, 10.0, 2.5 * 0.25e-3)
    depth = -z[:, 2]
    wet = depth > 0
    from sedarch.processes.wave_fronts import celerities
    cg = celerities(np.maximum(-z, 1e-3), 10.0)[2][:, 2]
    hrms = np.sqrt(8 * out['flux'][:, 2] / (RHO * G * cg))
    hexit = np.sqrt(8 * out['out'][:, 2] / (RHO * G * cg))
    broke = out['broke'][:, 2] & wet
    first = int(np.argmax(broke))
    check(broke.any() and broke[first:][wet[first:]].all(),
          f'breaking from {depth[first]:.2f} m of water to the shore')
    below(np.abs(hrms[broke] / depth[broke] / 0.42 - 1).max(), 1e-9,
          'Hrms / h where the waves enter a cell of the surf zone, against '
          '0.42')
    below((hexit[wet] / depth[wet]).max() - 0.42, 0.0, 'Hrms / h less 0.42 '
          'where the waves leave any wet cell')


def lowe_reef_flat():
    # Lowe et al. (2005), table 3, mean of the reef flat: u_b = 0.27 m/s,
    # omega = 1.00 1/s, f_w = 0.28 from k_w = 0.16 m
    ub, period = 0.27, 2 * math.pi / 1.00
    fw = W.friction_factor(ub, period, 0.16)
    check(abs(fw - 0.28) <= 0.04, f'f_w = {fw:.3f} for u_b = 0.27 m/s, T = '
          f'{period:.2f} s, A = {ub * period / (2 * math.pi):.2f} m, k_s = '
          '0.16 m (0.28 +- 0.04)')


def steep_beach():
    x = np.arange(40) * 10.0
    z = (-20 + x / 10.0)[:, None] * np.ones((40, 5))  # Shore at 200 m
    out = W.wave_power(z, 10.0, 0.0, 0.0, [group([270], 1.0, 10.0)])
    broke = out['surf'][1:-1, 2] > 0
    s = out['surf'][1:-1, 2][broke] / out['height'][1:-1, 2][broke]
    check(broke.sum() >= 3, f'{broke.sum()} cells of the surf zone')
    below(np.abs(s / 0.186 - 1).max(), 1e-12, 'S_surf / Hb against 1.86 x '
          '0.1, so 0.186 m for Hb = 1 m')
    below(abs(float(W.bed_in_motion(0.186, 0.1)) - 0.186), 0.0, 'S for '
          'S_surf 0.186 m and mixing_depth 0.1 m, less 0.186 m')
    check((out['surf'][out['height'] > 0][~(out['surf'][out['height'] > 0]
                                            > 0)] == 0).all() and
          float(W.bed_in_motion(0.0, 0.1)) == 0.1, 'S = mixing_depth where '
          'the waves do not break')


def bailard():
    d, ub, period, porosity = 0.2e-3, 0.5, 8.0, 0.4
    dstar = d * ((RHO_S / RHO - 1) * G / NU ** 2) ** (1 / 3)
    w = NU / d * (math.sqrt(10.36 ** 2 + 1.049 * dstar ** 3) - 10.36)
    a = ub * period / (2 * math.pi)
    fw = 0.00251 * math.exp(5.21 * (a / (2.5 * d)) ** -0.19)
    u3 = 4 * ub ** 3 / (3 * math.pi)
    u5 = 16 * ub ** 5 / (15 * math.pi)
    k = RHO * fw / 2 * (0.21 * u3 / 0.63 ** 2 + 0.025 ** 2 * u5 / w ** 2) / \
        ((RHO_S - RHO) * G * (1 - porosity)) * 1000 * 365.25 * 86400
    fw2 = W.friction_factor(ub, period, 2.5 * d)
    ws, p = W.sediment_constants([0.2])
    got = W.transport_rates(np.array([[fw2 * ub ** 3]]),
                            np.array([[fw2 * ub ** 5]]), ws, p)[0, 0, 0]
    below(abs(got / k - 1), 1e-12, f'K = {got:.4g} m2/ka (w = {w:.4f} m/s, '
          f'f_w = {fw:.4f}) against the hand value')


def mass():
    for name, z in seabeds().items():
        for thick, what in ((200.0, 'thick cover'), (0.05, 'thin cover')):
            top, s = bed(z, thick)
            before = s.layers.astype(float).sum(axis=(0, 1))
            start = top.astype(float)
            bad = [0, 0]

            def watch(b, a):
                bad[0] += int(((b >= 0) & (a > b)).sum())
                bad[1] += int(((b < 0) & (a > 0)).sum())
            _, moved, used = steps(top, s, [group([60, 140])], watch=watch)
            after = s.layers.astype(float).sum(axis=(0, 1))
            change = top.astype(float) - start
            below(abs(change.sum()) / moved, 1e-9, f'{name}, {what}: volume '
                  f'gained or lost over volume moved ({moved:.3g} m, '
                  f'{used} sub-steps)')
            if thick > 1:  # No rock is reached: the sizes balance alone
                below(np.abs(after - before).max() / moved, 1e-9,
                      f'{name}, {what}: the same of each size')
            else:  # Rock becomes sediment with the fractions of the rock
                rock = (after - before).sum()
                below(np.abs(after - before - rock * s.basement[0]).max() /
                      moved, 1e-9, f'{name}, {what}: of each size what '
                      f'{rock:.3g} m of rock gave')
            check(bad == [0, 0] and float(s.layers.min()) >= 0,
                  f'{name}, {what}: no cell above the sea gains, no bed '
                  'below the sea rises above it, no layer below 0')


def turned():
    maps = {'mirrored in x': (lambda a: a[::-1], lambda a: -a),
            'mirrored in y': (lambda a: a[:, ::-1], lambda a: 180 - a),
            'turned by 180': (lambda a: a[::-1, ::-1], lambda a: a + 180),
            'turned by 90': (lambda a: np.rot90(a), lambda a: a - 90),
            'x and y exchanged': (lambda a: a.T, lambda a: 90 - a)}
    sand = np.array([0.5, 0.2, 0.1])
    for name, z in seabeds().items():
        worst = [0.0, 0.0]
        for az in ([90], [125], [60, 140]):
            for d in (sand, DIAMETERS):
                top, s = bed(z, 3.0)
                e = steps(top, s, [group(az)], 3, diameters=d)[0]
                for f, g in maps.values():
                    t, s = bed(np.ascontiguousarray(f(z)), 3.0)
                    e2 = steps(t, s, [group([g(a) % 360 for a in az])], 3,
                               diameters=d)[0]
                    worst[0] = max(worst[0], np.abs(f(e) - e2).max() /
                                   e.max())
                    worst[1] = max(worst[1], np.abs(f(top) - t).max())
        below(worst[0], 1e-10, f'{name}: energy, over the largest')
        below(worst[1], 1e-9, f'{name}: bed of sand (0.5, 0.2, 0.1 mm) and '
              'of sand and silt (0.5, 0.2, 0.05 mm) (m)')


def strong():
    for name, z in seabeds().items():
        for thick in (200.0, 0.5):
            what = f'{name}, {thick:g} m of cover'
            top, s = bed(z, thick)
            before = s.layers.astype(float).sum(axis=(0, 1))
            start = top.astype(float)
            _, moved, used = steps(top, s, [group([60, 140], 3.0, 12.0)])
            change = top.astype(float) - start
            gain = s.layers.astype(float).sum(axis=(0, 1)) - before
            rock = gain.sum()  # The rock gives its own fractions
            check(np.isfinite(top).all() and np.isfinite(s.layers).all() and
                  float(s.layers.min()) >= 0, f'{what}: no NaN, no layer '
                  f'below 0 (bed {change.min():.1f} to {change.max():.1f} m, '
                  f'{used} sub-steps)')
            below(max(abs(change.sum()),
                      np.abs(gain - rock * s.basement[0]).max()) / moved,
                  1e-9, f'{what}: volume and each size, over volume moved')


def roughness(h):
    """The largest |4 h - the sum of its 4 neighbours| (m), inner cells"""
    return float(np.abs(4 * h[1:-1, 1:-1] - h[2:, 1:-1] - h[:-2, 1:-1] -
                        h[1:-1, 2:] - h[1:-1, :-2])[2:-2, 2:-2].max())


def thin_mud(through=None):
    """A muddy bed 3 m deep, nearly flat (1:1000 and 0.5 m of noise), with
    5 cm of cover over rock, under waves 1 m high; one call of 2 ka.
    Returns (surface before, after, cover before, after, rock worn, S,
    sub-steps)"""
    x = np.arange(24)[:, None] * DX * np.ones((1, 24))
    top = -3.0 - 1e-3 * x + 0.5 * (np.random.default_rng(3).random(
        x.shape) - 0.5)
    top, s = bed(top, 0.05, (0.0, 0.2, 0.8), (0.0, 0.4, 0.6))
    w, p = W.sediment_constants(DIAMETERS)
    out = W.wave_power(top, DX, 0.0, 0.0, [group([90], 0.5)],
                       W.median_roughness(s, DIAMETERS, 0.1))
    S = W.bed_in_motion(out['surf'], 0.1)

    def cover():
        return s.store[:, :s.count].astype(float).sum(axis=(1, 2)).reshape(
            s.ny, s.nx).T
    h0, c0 = top.astype(float), cover()
    kw = {} if through is None else {'through': through}
    _, used = W.carry_by_waves(top, s, DX, 0.0, 2.0, W.transport_rates(
        out['u3'], out['u5'], w, p), S, **kw)
    h1, c1 = top.astype(float), cover()
    return h0, h1, c0, c1, (h0 - c0) - (h1 - c1), S, used


def thin_cover():
    """Eq. 7 is a diffusion equation: it smooths the surface and cannot
    make it rougher. With sub-steps limited only by the change of the
    surface, a bed nearly flat under a large K (mud in shallow water) sends
    many times its S through a cell in one sub-step; the cell is made bare
    and its rock worn for all it sends out, the inflow fills it again and
    the surface turns into a checkerboard (example 54, step 2). The sub-steps
    are now limited also by the outflow of each cell, to THROUGH (64) times
    its S. The limit is compared with 16 times S, taken as converged: on
    this bed they are 2.1 cm (99 %) and 3.5 cm (largest) apart, and on
    example 54, step 2, 0.5 cm. The test allows 5 cm (ASSUMED: a margin
    above the measured 2 to 3.5 cm) and holds for this bed only: single
    calls of examples 05 and 49 are up to 8 and 12 cm (99 %), 31 and 56 cm
    (largest) apart. Whole runs with different limits can end metres apart,
    as small differences grow over the steps (docs/ENGINE.md)"""
    h0, h1, c0, c1, worn, S, used = thin_mud()
    r0, r1 = roughness(h0), roughness(h1)
    check(r1 <= r0, f'surface no rougher after the call: {r1:.3f} m '
          f'against {r0:.3f} m before ({used} sub-steps)')
    inner = (slice(2, -2), slice(2, -2))
    print(f'  ..     rock worn in the call: most {worn[inner].max():.3f} m, '
          f'cover + S {float((c0 + S)[inner].max()):.3f} m: the bed is '
          'planed over the sub-steps (the rock rule of slope dispersion, '
          'ASSUMED)')
    try:
        ref = thin_mud(16.0)[1]
    except TypeError:
        check(False, 'the sub-steps have no limit on the outflow of a cell')
        return
    d = np.abs(h1 - ref)
    check(float(d.max()) < 5e-2, 'surface with the outflow limit at 64 '
          f'against 16 times S: {np.percentile(d, 99):.2e} m (99 %), '
          f'{d.max():.2e} m (largest); within 5 cm (ASSUMED)')


COAST_SIZES = np.array([0.5, 0.2, 0.02])  # mm


def coast(dx, turn=None):
    """Bare rock that falls from 5 m above to 30 m below the sea over 100
    cells, and a little along the shore; turn: of the map"""
    i, j = np.meshgrid(np.arange(100), np.arange(30), indexing='ij')
    z = 5.0 - 0.35 * (i + 0.5) + 0.0525 * (j + 0.5)
    z = np.ascontiguousarray(z if turn is None else turn(z))
    return np.array(z, REAL), Strata(*z.shape, np.array([0.2, 0.5, 0.3]), 1)


def coast_waves(top, s, dx, azimuth=70.0):
    """What the waves of 1.5 m and 8 s give carry_by_waves()"""
    w, p = W.sediment_constants(COAST_SIZES)
    out = W.wave_power(top, dx, 0.0, 0.0, [group([azimuth])],
                       W.median_roughness(s, COAST_SIZES, 0.1))
    return (W.transport_rates(out['u3'], out['u5'], w, p),
            W.bed_in_motion(out['surf'], 0.1), W.rock_wear(out['v2']))


def cover(s):
    """Thickness of each sediment in each cell, (nx, ny, nsed)"""
    return s.store[:, :s.count].astype(float).sum(axis=1).reshape(
        s.ny, s.nx, s.nsed).transpose(1, 0, 2)


def stands_out(before, after, S):
    """The most a cell lies above or below its own height before and its
    neighbours after, in times its S (worked out apart from the code)"""
    a = np.pad(after, 1, mode='edge')
    near = np.stack([before, a[2:, 1:-1], a[:-2, 1:-1], a[1:-1, 2:],
                     a[1:-1, :-2]])
    return float(np.maximum((after - near.max(0)) / S,
                            (near.min(0) - after) / S).max())


def bare_coast():
    """On bare rock the shares of all sediments are 0 and the forecast of the
    change is 0, so the step would be done in one part and leave cells metres
    above or below their surroundings.

    The limit of 3 S against the step cut into 400 equal parts (ASSUMED) comes
    from the rule, not from a result: one S is what the rule lets a cell stand
    out, one S what it lets the neighbours do that the cell follows, and one S
    for the error of the implicit steps in time, as S is the finest detail of
    the model"""
    for dx in (25.0, 50.0, 200.0):
        top, s = coast(dx)
        worst, budget, far = 0.0, 0.0, {}
        for k in range(8):
            s.open_layer()
            rates, S, wear = coast_waves(top, s, dx)
            before, had = top.astype(float), cover(s)
            kept = s.store.copy(), s.count
            moved, used = W.carry_by_waves(top, s, dx, k, k + 1, rates, S,
                                           wear=wear)
            after, has = top.astype(float), cover(s)
            worst = max(worst, stands_out(before, after, S))
            # The rock a cell lost becomes sediment in the shares of the rock
            rock = (before - had.sum(2)) - (after - has.sum(2))
            gain = (has - had).sum((0, 1)) - rock.sum() * s.basement[0]
            budget = max(budget, np.abs(gain).max() / moved,
                         abs((after - before).sum()) / moved)
            if k in (0, 7) and HAVE_NUMBA:
                s2 = Strata(*top.shape, s.basement[0], 1)
                s2.store, s2.count = kept
                t2 = before.copy()
                for m in range(400):
                    W.carry_by_waves(t2, s2, dx, k + m / 400,
                                     k + (m + 1) / 400, rates, S, wear=wear)
                far[k + 1] = float((np.abs(after - t2) / S).max())
        check(worst <= 1.0, f'cells of {dx:g} m: in 8 steps a cell stands out '
              f'by {worst:.2f} S at most (limit 1)')
        for k, d in far.items():
            check(d <= 3.0, f'cells of {dx:g} m, step {k}: {d:.2f} S at most '
                  'from the step in 400 parts (limit 3)')
        below(budget, 1e-9, f'cells of {dx:g} m: volume, and each sediment '
              'against the rock worn, over the volume moved')
        check(float(s.store.min()) >= 0,
              f'cells of {dx:g} m: no layer below 0')

    first = {}
    turns = {'': (None, 70.0), 'mirrored in x': (lambda a: a[::-1], -70.0),
             'mirrored in y': (lambda a: a[:, ::-1], 110.0),
             'x and y exchanged': (lambda a: a.T, 20.0)}
    for name, (turn, azimuth) in turns.items():
        top, s = coast(25.0, turn)
        for k in range(3):
            s.open_layer()
            rates, S, wear = coast_waves(top, s, 25.0, azimuth % 360)
            W.carry_by_waves(top, s, 25.0, k, k + 1, rates, S, wear=wear)
        first[name] = top.astype(float)
        if turn:
            below(np.abs(turn(first['']) - first[name]).max(), 1e-9,
                  f'{name}: bed after 3 steps (m)')

    most = W.MOST_HALVINGS
    W.MOST_HALVINGS = 0
    try:
        top, s = coast(25.0)
        s.open_layer()
        rates, S, wear = coast_waves(top, s, 25.0)
        W.carry_by_waves(top, s, 25.0, 0.0, 1.0, rates, S, wear=wear)
        check(False, 'no halving left: the call stops')
    except ArithmeticError as e:
        check('stands out' in str(e), f'no halving left: "{e}"')
    finally:
        W.MOST_HALVINGS = most


BASE = """
[grid]
cellside = 100
[sediments]
diameters = [0.3, 0.08]
base_fractions = [0.5, 0.5]
[time]
start = 0
step_duration = 2
step_count = 3
[[dispersion]]
diffusivity = 50
"""
WAVE = '[[wave]]\nsources = [[300, 0.6, 7]]\nfactor = 1\n'


def whole_runs():
    from sedarch.io.result_file import read_result
    values = 'values = [' + ', '.join(
        '[' + ', '.join(f'{-14 + 1.1 * i + np.sin(1.3 * i * j):.3f}'
                        for i in range(22)) + ']' for j in range(12)) + ']\n'
    with tempfile.TemporaryDirectory() as d:
        def write(name, text, base=BASE):
            path = os.path.join(d, name + '.toml')
            with open(path, 'w') as f:
                f.write(f'output = "{os.path.join(d, name)}.gridb"\n' + base +
                        '[bathymetry]\n' + values + text)
            return path

        def go(name, text, base=BASE):
            r = subprocess.run([sys.executable, '-m', 'sedarch',
                                write(name, text, base)], cwd=ROOT,
                               capture_output=True, text=True)
            if r.returncode:
                check(False, (r.stdout + r.stderr)[-500:])
            last = read_result(os.path.join(d, name + '.gridb')).layers
            return (np.asarray(last[-1].surface).tobytes(), [
                np.asarray(x).tobytes() for y in last for x in y.sed or ()],
                np.asarray(last[-1].maps['WAVE_ERG_MAP'], float)
                if text else None, r.stdout + r.stderr,
                np.asarray(last[0].surface, float))

        rest = go('none', '')
        a = go('a', WAVE)
        check(a[0] != rest[0] and 'transport "average"' in a[3],
              'waves move the bed; the log names the rule')
        b = go('b', WAVE + 'sed_factor = 0\n')
        check(b[:2] == rest[:2] and b[2].max() > 0, 'sed_factor 0: surface '
              'and layers of the run without waves, byte for byte')
        b = go('c', WAVE + 'sed_factor = 1\n[wave_fronts]\n'
               'transport = "average"\n')
        check(b[:2] == a[:2] and (b[2] == a[2]).all(),
              'sed_factor 1 and transport "average" are the '
              'default')
        b = go('d', WAVE.replace('0.6', '1.2'))
        c = go('e', WAVE.replace('= 1\n', '= 2\n'))
        check(b[:2] == c[:2] and (b[2] == c[2]).all(), 'factor 2: the same '
              'as twice the amplitude')
        rough = BASE.replace('base_fractions', 'roughness = [0.16, 0.16]\n'
                             'base_fractions')
        b = go('f', WAVE, rough)
        deep = a[4] < -8
        more = b[2][deep].sum() / a[2][deep].sum()
        check(more > 1.5 and b[0] != a[0], f'roughness 0.16 m: {more:.2f} '
              'times the energy spent in more than 8 m of water')
        fronts = WAVE + '[wave_fronts]\n'
        for text, base, want in (
                (fronts + 'transport = "other"\n', BASE, '"average" or'),
                (fronts + 'max_change = 1\n', BASE, 'shoreface'),
                (WAVE.replace('factor = 1', 'factor = -1'), BASE,
                 '0 or more'),
                (WAVE, rough.replace('0.16, 0.16', '0.16'), 'one value per'),
                (WAVE, rough.replace('0.16, 0.16', '0.16, -1'), 'above 0'),
                (WAVE.replace('factor = 1', 'factor = 2') + '[wave_fronts]\n'
                 'transport = "shoreface"\n', BASE, 'share of the time')):
            message = ''
            try:
                read_run(write('bad', text, base))
            except InputError as e:
                message = str(e)
            check(want in message, message.replace(d + os.sep, '') or
                  f'no message for {text!r}')


BEFORE = {'05': 40.7, '22': 50.3, '49': 50.1}


def speed():
    folder = os.path.join(ROOT, 'examples')
    names = {n: next(x for x in sorted(os.listdir(folder))
                     if x.startswith(n + '_')) for n in BEFORE}
    with tempfile.TemporaryDirectory() as d:
        todo, running, took = list(BEFORE), {}, {}
        while todo or running:
            while todo and len(running) < 2:
                n = todo.pop(0)
                out = os.path.join(d, n + '.gridb')
                running[n] = (time.time(), subprocess.Popen(
                    [sys.executable, '-m', 'sedarch', '--set',
                     f'output="{out}"', os.path.join(
                         'examples', names[n], 'run.toml')],
                    cwd=ROOT, stdout=subprocess.DEVNULL,
                    stderr=subprocess.DEVNULL))
            for n, (t, p) in list(running.items()):
                if p.poll() is not None:
                    took[n] = (time.time() - t, p.returncode)
                    del running[n]
            time.sleep(0.2)
    for n in BEFORE:
        t, code = took[n]
        check(code == 0 and t <= 1.5 * BEFORE[n], f'example {n}: {t:.1f} s '
              f'against {BEFORE[n]:.1f} s before ({t / BEFORE[n]:.2f} times)')


TESTS = [('Power', power), ('Friction alone', friction_alone),
         ('Plane beach of 1:50', plane_beach),
         ('Reef flat of Lowe et al.', lowe_reef_flat),
         ('Beach of 1:10', steep_beach), ('Eq. 8 by hand', bailard),
         ('Mass and the sea surface', mass), ('Mirrored and turned', turned),
         ('Strong waves', strong),
         ('Thin cover under a large K', thin_cover),
         ('Plain coast on bare rock', bare_coast),
         ('Whole runs', whole_runs),
         ('Speed', speed)]


def main():
    p = argparse.ArgumentParser(description='Benchmarks of the averaged waves')
    p.add_argument('--no-numba', action='store_true')
    p.add_argument('--only', default='')
    a = p.parse_args()
    print(f'{"with" if HAVE_NUMBA else "without"} numba')
    only = [int(x) for x in a.only.split(',') if x]
    for k, (name, fn) in enumerate(TESTS, 1):
        if not only or k in only:
            print(f'{k}. {name}')
            fn()
    print(f'\n{failures} failure(s)' if failures else '\nAll passed')
    return 1 if failures else 0


if __name__ == '__main__':
    sys.exit(main())
