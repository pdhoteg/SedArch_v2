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
"""Benchmarks of the waves (processes/wave_fronts.py) and of the sediment they
move (processes/wave_shoreface.py).

  python3 validation/wave_shoreface_benchmarks.py [options]

  --no-numba   run as if numba were not installed
  --only N,N   these tests only
SEDARCH_PRECISION=32 runs everything in single precision, with the limits
marked (32). wave_front_benchmarks.py has more tests of the wave fronts.

 1. Plane beach, waves at 45 degrees: Snell's law, height against linear
    theory before the waves break, energy in = energy lost.
 2. Breaking on slopes 0.002, 0.01 and 0.03: the depth where half the energy
    is lost for cells of 25 and 100 m.
 3. Wave heights measured in six flume tests (data/surf_zone_heights.csv).
 4. Equations 4, 5, 5a and 6 against bisection in plain Python.
 5. Equations 7 to 9 and the settling speed against plain Python; the lower
    limit of the settling speed for mud.
 6. Depth where a shoreface needs 1000 years to respond (Ortiz and Ashton
    2016, Fig. 6).
 7. Deepest movement of sand under three sets of waves.
 8. One size: a step against a direct solver of eq. 10; two sizes: many steps
    against small explicit steps, both written separately.
 9. Coast in cells of 50, 100 and 200 m: shore, bed, sea level limit, volume.
10. Map with islands, thin sediment, four sizes, two groups and three
    directions: mass of each size, nothing negative, no film on bare rock, sea
    level limit, land, coarse sediment nearer the shore. States in which the
    solver could fail or take very short steps.
11. What factor and sed_factor do; a group split in two; no waves, no change.
12. Grid turned by 90 degrees, sizes in another order, copies of the classes.
13. Dry grid, deep water, one row, closed edges.
14. When the waves are computed again: max_change, the lower limit.
15. With the onshore drift: no onshore part but at the shore.
16. With and without numba: the same (starts this script again).
17. Keys of the run file, old numbers of breaking, and bad values.
18. Whole runs: mass, files, maps, currents, a restart, [structure]
    sub-steps, sources, the log.
19. Rivers after waves: bare rock has no sediment left at all.
20. and 24. Rules of the grid edges.
21. to 23. Shares of the time, rules at the shore, limits of the solver.
25. Mirrored and turned grids.
26. to 29. Offshore and side edges against longer and wider grids: the mean
    change of the bed within 10 %.
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import subprocess
import sys
import tempfile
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
from sedarch.numerics import REAL, SINGLE  # noqa: E402
from sedarch.processes import wave_fronts as F  # noqa: E402
from sedarch.processes import wave_shoreface as W  # noqa: E402
from sedarch.processes.wave_drift import critical_shields  # noqa: E402

G, RHO, RHO_S, NU = 9.81, 1025.0, 2650.0, 1.0e-6
failures = 0


def limit(double, single):
    return single if SINGLE else double


def check(ok, text):
    global failures
    failures += not ok
    print(f'   {"pass" if ok else "FAIL"}  {text}')


def below(x, most, text):
    check(x <= most, f'{text}: {x:.2e} (limit {most:.0e})')


def group(sources, factor=1.0, sed_factor=0.1):
    """sources: (azimuth, amplitude, period) of each"""
    return SimpleNamespace(
        factor=factor, sed_factor=sed_factor, time_curve=Curve(),
        sources=np.array(sources, float).T)


def settings(limit=None, breaker_index=None, roughness=6e-4, friction=0.0,
             neighbours=0):
    return SimpleNamespace(neighbours=neighbours, roughness=roughness,
                           friction=friction, limit=limit,
                           breaker_index=breaker_index)


def bed(top, fractions, thickness, rock=None, ncopy=1, layers=1):
    """Surface and layers of the fractions over the rock; thickness (m): one
    for all cells or a map"""
    f = np.asarray(fractions, float)
    s = Strata(*top.shape, f if rock is None else rock, ncopy)
    one = np.asarray(thickness) * np.ones(top.shape) / layers
    for _ in range(layers):
        s.open_layer()
        s.lay(np.asarray(one[:, :, None] * f, REAL))
    s.open_layer()
    return np.array(top, REAL), s


def move(top, s, dx, time, groups, sizes, calls=1, sea=0.0, depth=0.1,
         set_=None, seen=None, **kw):
    """Movement by waves for time (ka) in a number of calls; seen: a list that
    gets the surfaces the waves are computed over"""
    def waves(h):
        if seen is not None:
            seen.append(np.array(h, float))
        return F.wave_sources(h, dx, sea, 0.0, groups, set_ or settings())

    total = dict(updates=0, steps=0, again=0, short=0, moved=0.0, edges=0.0)
    summed = tuple(total)
    total['shallow'] = {}
    step = outside = None
    for _ in range(calls):
        r = W.move_by_waves(
            top, s, dx, time / calls, sea, waves, sizes, depth,
            first_step=step, outside=outside, **kw)
        step, outside = r['step'], r['outside']
        for k in summed:
            total[k] = total[k] + r[k]
        total['rules'] = r['rules']  # Of the last update
        total['shallow'].update(r['shallow'])
        total['wide'] = outside.wide if outside else [0] * 4
        total['cut'] = r['cut']
    return total


CLOSED = (False,) * 4  # Grid edges, west, east, south, north
PROFILE = ('open', 'open', 'closed', 'closed')  # A strip across the shore
PINNED = ('pinned',) * 4  # The surfaces the waves see are those of the grid


def through(r, dx):
    """Thickness (m over one cell) that left over the grid edges, for each
    size"""
    return np.asarray(r['edges'], float).sum(axis=0) / dx ** 2


def mass(s):
    return s.store.sum(axis=(0, 1), dtype=np.float64)


def cover(s, shape):
    """Thickness of the sediment (m), a map"""
    return s.store[:, :s.count].sum((1, 2), dtype=np.float64).reshape(
        shape[1], shape[0]).T


def beach(slope, dx, deepest, ny=3, above=0.0):
    """Plane beach down to the depth deepest; x points offshore"""
    n = int(round((deepest + above) / slope / dx))
    x = (np.arange(n) + 0.5) * dx
    return np.repeat((above - slope * x)[:, None], ny, 1)


# 1 --------------------------------------------------------------------------

def plane_beach():
    slope, period, h0 = 0.01, 8.0, 0.5
    for dx, most in ((200.0, 2.0), (50.0, 1.0)):
        ny = int(24000 / dx)
        top = beach(slope, dx, 40.0, ny)
        # Waves from 45 degrees off the line across the shore
        r = F.wave_front_source(top, dx, 0.0, 45.0, h0, period, friction=1e-9)
        j = ny // 4  # Away from the edge the waves do not come in by
        d = -top[:, j]
        _, c, cg = (a[:, 0] for a in F.celerities(d[:, None], period))
        c0 = G * period / (2 * math.pi)
        want = np.arcsin(math.sin(math.radians(45)) * c / c0)
        got = np.arctan2(np.abs(r['sy'][:, j]), np.abs(r['sx'][:, j]))
        on = (d > 4 * h0) & (d < 35)
        worst = np.degrees(np.abs(got - want))[on].max()
        check(worst < most, f'cells of {dx:g} m: direction within '
              f'{worst:.2f} degrees of Snell (limit {most:g})')
    # Height: waves straight on the beach
    for dx in (200.0, 50.0):
        top = beach(slope, dx, 40.0)
        r = F.wave_front_source(top, dx, 0.0, 90.0, h0, period, friction=1e-9)
        d = -top[:, 1]
        cg = F.celerities(d[:, None], period)[2][:, 0]
        want = h0 * np.sqrt(G * period / (4 * math.pi) / cg)
        on = d > 6 * h0
        err = np.abs(r['height'][on, 1] / want[on] - 1).max()
        below(err, 5e-3, f'cells of {dx:g} m: height before breaking, '
              'relative error')
        lost = r['dissipation'].sum() * dx * dx
        below(abs(lost / (r['came'] - r['left']) - 1), 1e-12,
              'energy lost over energy that came in, less 1')


# 2 --------------------------------------------------------------------------

def slopes():
    for slope in (0.002, 0.01, 0.03):
        half = []
        for dx in (25.0, 100.0):
            top = beach(slope, dx, 30.0)
            r = F.wave_front_source(top, dx, 0.0, 90.0, 2.0, 8.0,
                                    friction=1e-9)
            lost = np.cumsum(r['dissipation'][::-1, 1]) * dx
            side = np.arange(len(lost), -1, -1) * dx * slope  # depth
            half.append(np.interp(0.5 * lost[-1], np.r_[0, lost], side))
        d = abs(half[1] / half[0] - 1)
        check(d < 0.25, f'slope {slope:g}: half the energy is lost beyond '
              f'{half[0]:.2f} m (cells of 25 m) and {half[1]:.2f} m (100 m) '
              f'of depth, {100 * d:.0f} % apart (limit 25 %)')


# 3 --------------------------------------------------------------------------

def flume_cases():
    cases = {}
    path = os.path.join(ROOT, 'validation/data/surf_zone_heights.csv')
    with open(path) as f:
        for row in csv.DictReader(x for x in f if x[0] != '#'):
            c = cases.setdefault(row['case'], {'depth': [], 'height': []})
            if row['x_m']:
                c[row['kind']].append((float(row['x_m']),
                                       float(row['value'])))
            else:
                c[row['kind']] = float(row['value'])
    return cases


def measured_waves():
    cases = flume_cases()
    check(len(cases) == 6, f'{len(cases)} cases')
    for name, c in cases.items():
        depth, height = np.array(c['depth']), np.array(c['height'])
        n = 400
        dx = c['x_start'] / n
        x = c['x_start'] - (np.arange(n) + 0.5) * dx  # from the shore
        top = np.repeat(-np.interp(x, *depth.T)[:, None], 3, 1)
        period = 1 / c['f_peak']
        # The height in deep water with the energy flux at the start
        start = np.interp(c['x_start'], *depth.T)
        cg = F.celerities(np.array([[start]]), period)[2][0, 0]
        h0 = c['h_in'] * math.sqrt(cg / (G * period / (4 * math.pi)))
        out = []
        for gamma, most in ((0.73, 10), (None, 6)):
            r = F.wave_front_source(top, dx, 0.0, 270.0, h0, period,
                                    gamma=gamma, friction=1e-9)
            got = np.interp(height[:, 0], x[::-1], r['height'][::-1, 1])
            e = 100 * math.sqrt(np.mean((got - height[:, 1]) ** 2)) / c['h_in']
            out.append((e, most))
        check(all(e < most for e, most in out),
              f'case {name}, {len(height)} points: error {out[0][0]:.1f} % '
              f'with breaker_index 0.73 (limit 10), {out[1][0]:.1f} % with '
              'eq. 5a (limit 6)')


# 4 --------------------------------------------------------------------------

def bisect(fn, lo, hi, times=200):
    """Root of fn, which rises from below 0 at lo to above 0 at hi"""
    for _ in range(times):
        mid = 0.5 * (lo + hi)
        if fn(mid) > 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def wave_number(d, period):
    w2 = (2 * math.pi / period) ** 2
    return bisect(lambda k: G * k * math.tanh(k * d) - w2, 0, 1e3)


def swart(excursion, roughness):
    a = excursion / roughness
    return 0.3 if a <= 1.57 else 0.00251 * math.exp(5.21 * a ** -0.19)


def breaking_laws():
    """A flat bed, so that the flux changes by the losses alone"""
    period, h0, dx, n = 8.0, 2.0, 1.0, 60
    for d in (2.5, 4.0):
        r = F.wave_front_source(np.full((n, 3), -d), dx, 0.0, 90.0, h0,
                                period, roughness=0.05)
        k = wave_number(d, period)
        w = 2 * math.pi / period
        cg = 0.5 * w / k * (1 + 2 * k * d / math.sinh(2 * k * d))
        s0 = h0 / (G * period ** 2 / 2 / math.pi)
        gamma = 0.5 + 0.4 * math.tanh(33 * s0)
        hm = 0.88 / k * math.tanh(gamma * k * d / 0.88)
        h = r['height'][::-1, 1]
        worst = [0, 0, 0]
        for i in range(5, n - 5):
            ratio = (h[i] / hm) ** 2
            q = 1.0 if ratio >= 1 else bisect(
                lambda q: (1 - q) / -math.log(q) - ratio, 1e-300, 1 - 1e-15)
            u = math.pi * h[i] / (period * math.sinh(k * d))
            lost = RHO * G / (4 * period) * q * hm * hm + \
                2 / (3 * math.pi) * RHO * swart(u / w, 0.05) * u ** 3
            # Loss from the fall of the flux at the neighbouring nodes
            flux = RHO * G * h[i - 1:i + 2] ** 2 / 8 * cg
            fall = (flux[0] - flux[2]) / (2 * dx)
            for j, (a, b) in enumerate((
                    (r['broken'][::-1, 1][i], q), (r['ubot'][::-1, 1][i], u),
                    (r['dissipation'][::-1, 1][i], lost))):
                worst[j] = max(worst[j], abs(a / b - 1))
            if i == 20:
                below(abs(fall / lost - 1), 1e-2, f'depth {d:g} m, '
                      f'H/H_m {math.sqrt(ratio):.2f}: fall of the flux over '
                      'eqs. 5 and 6, less 1')
        below(worst[0], 1e-6, 'share of breaking waves, relative error')
        below(worst[1], 1e-9, 'near-bed speed, relative error')
        below(worst[2], 1e-2, 'energy lost, relative error')


# 5 --------------------------------------------------------------------------

def settling(d):
    """Soulsby (1997), eq. 102"""
    x = d * ((RHO_S / RHO - 1) * G / NU ** 2) ** (1 / 3)
    return NU / d * (math.sqrt(10.36 ** 2 + 1.049 * x ** 3) - 10.36)


def rates_by_hand(u, c, kd, q, omega, d, efficiency=0.01, rest=True,
                  mud=True):
    """K_i (m2/ka) and S_i of eqs. 7 to 9; rest: with the threshold; mud:
    with the lower limit of the settling speed"""
    shields = 0.5 * swart(u / omega, 2.5 * d) * u * u / \
        ((RHO_S / RHO - 1) * G * d)
    if rest and shields < critical_shields(d):
        return 0.0, 0.0
    u1 = (1 - q) * 3 * u * u / (4 * c)
    u2 = min(3 * u * u / (4 * c * math.sinh(kd) ** 2), u / 4)
    w = settling(max(d, 6.25e-5) if mud else d)  # Mud settles as the finest
    # sand does
    ki = 16 * efficiency * 0.01 / (15 * math.pi) * u ** 5 / \
        (w * w * (RHO_S / RHO - 1) * G * 0.6)
    return ki * 365.25 * 86400 * 1000, w / u ** 2 * (5 * u1 + 3 * u2)


def rates():
    sizes = [2, 0.25, 0.05]
    depths = np.array([2.0, 3.0, 6.0, 15.0, 40.0])
    for factor, sed, eff in ((1.0, 1.0, 0.01), (0.3, 0.2, 0.02)):
        worst = [0, 0]
        still = 0
        for d in depths:  # A flat bed for each depth
            top = np.full((5, 5), -d)
            src = F.wave_sources(top, 100.0, 0.0, 0.0, [group(
                [[90, 1.0, 8.0]], factor, sed)], settings())
            k, vx, vy = W.transport_rates(src, sizes, eff)
            w = src[0].waves
            at = (2, 2)
            for i, mm in enumerate(sizes):
                ki, si = rates_by_hand(
                    w['ubot'][at], w['celerity'][at],
                    w['wavenumber'][at] * d, w['broken'][at],
                    2 * math.pi / 8, mm * 1e-3, eff)
                ki *= factor * sed
                if ki == 0:
                    still += 1
                    check(k[i][at] == 0, f'{mm} mm at {d:g} m: at rest')
                    continue
                worst[0] = max(worst[0], abs(k[i][at] / ki - 1))
                # The waves come from the east: s = (-1, 0)
                worst[1] = max(worst[1], abs(vx[i][at] / (-ki * si) - 1),
                               abs(vy[i][at] / ki))
        check(0 < still < 10, f'{still} of 15 sizes and depths at rest')
        below(worst[0], 1e-3, 'K_i, relative error')
        below(worst[1], 1e-3, 'K_i S_i, relative error')
    # At the limit of motion a cell moves by its share above the threshold
    top = beach(0.002, 100.0, 60.0)
    src = F.wave_sources(top, 100.0, 0.0, 0.0, [group([[90, 1, 8.0]])],
                         settings())
    k = W.transport_rates(src, [0.25])[0][0][:, 1]
    full = np.array([rates_by_hand(u, 1, 1, 0, 2 * math.pi / 8, 2.5e-4,
                                   rest=False)[0]
                     for u in src[0].waves['ubot'][:, 1]]) * 0.1
    share = (k / full)[top[:, 1] < -15]
    part = (share > 1e-6) & (share < 1 - 1e-6)
    check(part.sum() in (1, 2) and (np.diff(share) < 1e-9).all() and
          share[0] > 1 - 1e-6 and share[-1] == 0,
          'share of the cell at the limit of motion: ' +
          ', '.join(f'{x:.2f}' for x in share[part]))
    mud_limit()


def mud_limit():
    """Grains below 0.0625 mm settle as fast as that size; coarser ones are
    not changed; what moves at all still depends on the size itself"""
    sizes = [0.02, 0.0625, 0.07, 0.25, 1.0]
    src = F.wave_sources(np.full((5, 5), -3.0), 100.0, 0.0, 0.0, [group(
        [[90, 1.0, 8.0]], 1.0, 1.0)], settings())
    k, vx, _ = W.transport_rates(src, sizes)
    w, at = src[0].waves, (2, 2)
    check(k[0][at] == k[1][at] > 0 and vx[0][at] == vx[1][at],
          'moved by the waves, 0.02 and 0.0625 mm have the same K_i and S_i')
    worst = 0.0
    for i in (1, 2, 3, 4):
        ki = rates_by_hand(w['ubot'][at], w['celerity'][at],
                           3 * w['wavenumber'][at], w['broken'][at],
                           2 * math.pi / 8, sizes[i] * 1e-3, mud=False)[0]
        worst = max(worst, abs(k[i][at] / ki - 1))
    below(worst, 1e-3, 'no limit for 0.0625 mm and more: K_i, relative error')
    rest = [critical_shields(d * 1e-3) * (RHO_S / RHO - 1) * G * d * 1e-3
            for d in sizes[:2]]  # As a stress over the density
    check(abs(rest[0] / rest[1] - 1) > 0.05, 'their thresholds differ')
    lowest = []
    for mm in sizes[:2]:
        depths = np.arange(5.0, 120.0, 1.0)
        top = np.repeat(-depths[:, None], 3, 1)
        k = W.transport_rates(F.wave_sources(top, 100.0, 0.0, 0.0, [group(
            [[90, 1.0, 8.0]], 1.0, 1.0)], settings()), [mm])
        k = k[0][0][:, 1] if k is not None else np.zeros(len(depths))
        lowest.append(depths[k > 0].max())
    check(lowest[0] != lowest[1], 'and so do the depths where they stop, '
          f'{lowest[0]:.0f} and {lowest[1]:.0f} m')


# 6, 7 -----------------------------------------------------------------------

def response_depth():
    """T = x^2 / D, with x the length of the equilibrium profile from 2 m of
    depth and D the diffusivity, as in Ortiz and Ashton"""
    period = 10.0
    z = np.arange(2, 80, 0.05)
    k, c, cg = (a[:, 0] for a in F.celerities(z[:, None], period))
    for h0, want in ((1, 15.5), (3, 29), (5, 38)):
        h = h0 * np.sqrt(G * period / (4 * math.pi) / cg)
        u = math.pi * h / (period * np.sinh(k * z))
        src = [F.WaveSource(1.0, 1.0, period, dict(
            ubot=u[:, None], celerity=c[:, None], wavenumber=k[:, None],
            depth=z[:, None], broken=0 * z[:, None], sx=0 * z[:, None] + 1,
            sy=0 * z[:, None], height=h[:, None]))]
        ki, v, _ = W.transport_rates(src, [0.25])
        ki, s = ki[0, :, 0], v[0, :, 0] / np.maximum(ki[0, :, 0], 1e-300)
        on = ki > 0

        def depth(fk, fs):
            x = np.r_[0, np.cumsum(0.5 * (1 / s[on][1:] + 1 / s[on][:-1]) /
                                   fs * np.diff(z[on]))]
            return np.interp(1.0, x * x / (fk * ki[on]), z[on])

        got = depth(1, 1)
        # Read off the figure; a K or S twice or half as large is further
        # off than the limit
        off = [abs(depth(a, b) / want - 1) for a, b in
               ((2, 1), (0.5, 1), (1, 2), (1, 0.5))]
        check(abs(got / want - 1) < 0.04 and min(off) > 0.04,
              f'waves of {h0} m: 1000 years at {got:.1f} m, about {want} m '
              f'in the paper, {abs(got / want - 1):.1%} off (limit 4 %); '
              'twice or half K or S: ' +
              ', '.join(f'{o:.1%}' for o in off) + ' off')


def deepest_movement():
    depths = []
    for h0, period in ((1, 6), (2, 8), (3, 10)):
        top = beach(0.002, 100.0, 90.0)
        src = F.wave_sources(top, 100.0, 0.0, 0.0, [group(
            [[90, h0 / 2, period]])], settings())
        k = W.transport_rates(src, [0.25])[0][0][:, 1]
        depths.append(-top[k > 0, 1].min())
    check(depths[0] < depths[1] < depths[2], 'sand of 0.25 mm moves down to '
          + ', '.join(f'{d:.0f}' for d in depths) + ' m under waves of 1 m '
          'and 6 s, 2 m and 8 s, 3 m and 10 s')


# 8 --------------------------------------------------------------------------

def sharp(value=1e-7):
    """Solve the steps of the test that follows to value (m)"""
    old = W.SETTLED
    W.SETTLED = value
    return old


def direct(edges=CLOSED, time=1.0):
    """One size in thick sediment under water: eq. 10 is linear then and a
    dense matrix holds all cells. The rates are those of the code (test 5).
    A cell on a pinned edge passes on what crosses its face along the normal
    of that edge: that face leaves it alone. Over a ghost edge a cell loses
    its own K S s (no slope across it). time: ka, short enough that no cell
    reaches the sea"""
    rng = np.random.default_rng(4)
    nx, ny, dx = 14, 11, 100.0
    top = -8 - 1.0 * np.arange(nx)[:, None] + rng.normal(0, 0.4, (nx, ny))
    groups = [group([[300, 1.0, 8.0], [230, 0.5, 6.0]], 0.5, 0.02)]
    top, s = bed(top, [1.0], 60.0)
    start = top.astype(float)
    sources = F.wave_sources(start, dx, 0.0, 0.0, groups, settings())
    k, vx, vy = (a[0] for a in W.transport_rates(sources, [0.25]))
    rules = W.edge_rules(edges, sources)
    pinned = [x == 'pinned' for x in rules]
    n = nx * ny
    a, b = np.eye(n), start.ravel().copy()
    lam = time / dx ** 2
    for ix in range(nx):
        for iy in range(ny):
            for jx, jy, v in ((ix + 1, iy, vx), (ix, iy + 1, vy)):
                if jx == nx or jy == ny:
                    continue
                p, q = ix * ny + iy, jx * ny + jy
                km = 0.5 * lam * (k[ix, iy] + k[jx, jy])
                vm = 0.5 * lam * dx * (v[ix, iy] + v[jx, jy])
                # p loses km (hp - hq) + vm, q gains it
                if jx > ix:
                    first, last = pinned[0] and ix == 0, \
                        pinned[1] and jx == nx - 1
                else:
                    first, last = pinned[2] and iy == 0, \
                        pinned[3] and jy == ny - 1
                if not first:
                    a[p, p] += km
                    a[p, q] -= km
                    b[p] -= vm
                if not last:
                    a[q, q] += km
                    a[q, p] -= km
                    b[q] += vm
            p = ix * ny + iy
            for e, on, v, sign in ((0, ix == 0, vx, -1),
                                   (1, ix == nx - 1, vx, 1),
                                   (2, iy == 0, vy, -1),
                                   (3, iy == ny - 1, vy, 1)):
                if rules[e] == 'ghost' and on:
                    b[p] -= sign * lam * dx * v[ix, iy]
    want = np.linalg.solve(a, b).reshape(nx, ny)
    old = sharp()
    r = W.move_by_waves(top, s, dx, time, 0.0, lambda h: F.wave_sources(
        h, dx, 0.0, 0.0, groups, settings()), [0.25], 0.1, max_change=1e3,
        first_step=time, edges=edges)
    W.SETTLED = old
    check(r['steps'] == 1 and r['updates'] == 1, 'one step')
    below(np.abs(top - want).max() / np.abs(want - start).max(),
          limit(1e-6, 1e-5), f'one size, edges {"/".join(rules)} (W/E/S/N), '
          f'largest change {np.abs(want - start).max():.2f} m: error over it')
    if any(x != 'closed' for x in rules):
        change = (top.astype(float) - start).sum()
        below(abs(change + through(r, dx).sum()) / np.abs(top - start).sum(),
              limit(1e-11, 1e-6), f'volume {change:.2f} m in, '
              f'{-through(r, dx).sum():.2f} m in over the edges: balance '
              'over volume moved')


def explicit(h, shares, deposit, depth, k, v, dx, time, steps):
    """Two or more sizes along a line by small explicit steps. A mixing layer
    of fixed thickness (Hirano 1971) over one layer that takes what is buried
    over thick sediment of the first shares. Plain NumPy, no routine of the
    program"""
    h = h.copy()
    n, m = len(h), len(shares)
    mix = np.repeat(depth * shares[None], n, 0)
    under = np.zeros((n, m))
    dt = time / steps
    for _ in range(steps):
        f = mix / depth
        q = np.zeros((n + 1, m))
        km, vm = 0.5 * (k[1:] + k[:-1]), 0.5 * (v[1:] + v[:-1])
        rate = vm - km * np.diff(h)[:, None] / dx
        q[1:-1] = np.where(rate > 0, rate * f[:-1], rate * f[1:])
        gain = -np.diff(q, axis=0) * dt / dx
        h += gain.sum(1)
        mix += gain
        over = mix.sum(1) - depth
        for c in range(n):
            if over[c] > 0:  # Buried
                part = mix[c] * over[c] / (depth + over[c])
                mix[c] -= part
                under[c] += part
            else:
                need = -over[c]
                t = under[c].sum()
                take = under[c] * (min(1.0, need / t) if t > 0 else 0.0)
                under[c] -= take
                mix[c] += take + (need - take.sum()) * shares
    deposit[:] = under + mix
    return h


def two_sizes():
    n, dx, time = 24, 100.0, 1.0
    x = np.arange(n)
    start = -7 - 0.5 * x + 1.0 * np.sin(0.9 * x)
    shares = np.array([0.6, 0.4])
    sizes = [0.3, 0.15]
    groups = [group([[270, 1.0, 8.0]], 1.0, 0.001)]
    # The waves come from the side of small x: the deep water is there
    start = start[::-1]
    k, vx, _ = W.transport_rates(F.wave_sources(
        np.repeat(start[:, None], 3, 1), dx, 0.0, 0.0, groups, settings()),
        sizes)
    k, v = k[:, :, 1].T, vx[:, :, 1].T
    steps = int(np.ceil(k.max() * time / dx ** 2 / 0.1))
    layers = np.zeros((n, 2))
    want = explicit(start, shares, layers, 0.1, k, v, dx, time, steps)
    errors = []
    old = sharp(1e-5), W.GROWTH
    W.GROWTH = 1.0  # Steps of the same length
    fixed = F.wave_sources(np.repeat(start[:, None], 3, 1), dx, 0.0, 0.0,
                           groups, settings())
    for parts in (20, 80, 320):
        top, s = bed(np.repeat(start[:, None], 3, 1), shares, 40.0)
        # The waves stay those of the start
        r = W.move_by_waves(top, s, dx, time, 0.0, lambda h: fixed, sizes,
                            0.1, max_change=1e3, first_step=time / parts,
                            edges=CLOSED)
        if r['steps'] != parts:
            check(False, f'{r["steps"]} steps, not {parts}')
        errors.append(np.abs(top[:, 1] - want).max())
    W.SETTLED, W.GROWTH = old
    big = np.abs(want - start).max()
    print(f'         {steps} explicit steps; largest change {big:.2f} m; '
          'error with 20, 80, 320 steps ' +
          ', '.join(f'{e:.4f}' for e in errors) + ' m')
    check(errors[2] < errors[1] < errors[0] and errors[2] < 0.005 * big,
          'two sizes: the error falls with the step, at last below 0.5 %')


def full_cells():
    """One size where waves fill cells up to the sea: a pressure in a full
    cell holds back what comes in and leaves alone what goes out. Cell by
    cell with bisection, again and again; no routine of the program but the
    rates"""
    rng = np.random.default_rng(6)
    nx, ny, dx, time = 12, 7, 100.0, 1.0
    top = np.minimum(-5.0 + 0.45 * np.arange(nx)[:, None] +
                     rng.normal(0, 0.3, (nx, ny)), -0.2)
    groups = [group([[280, 1.0, 8.0]], 1.0, 0.004)]
    top, s = bed(top, [1.0], 60.0)
    start = top.astype(float)
    k, vx, vy = (a[0] for a in W.transport_rates(F.wave_sources(
        start, dx, 0.0, 0.0, groups, settings()), [0.25]))
    lam = time / dx ** 2

    def faces(ix, iy):
        for jx, jy, v, sign in ((ix - 1, iy, vx, 1), (ix + 1, iy, vx, -1),
                                (ix, iy - 1, vy, 1), (ix, iy + 1, vy, -1)):
            if 0 <= jx < nx and 0 <= jy < ny:
                yield jx, jy, 0.5 * lam * (k[ix, iy] + k[jx, jy]), \
                    0.5 * lam * dx * sign * (v[ix, iy] + v[jx, jy])

    h, push = start.copy(), np.zeros((nx, ny))  # push: the pressure (m)
    around = [[list(faces(ix, iy)) for iy in range(ny)] for ix in range(nx)]

    def inflow(ix, iy, z, p):
        t = 0.0
        for jx, jy, c, drift in around[ix][iy]:
            f = c * (h[jx, jy] - z) + drift  # Into this cell
            t += max(f - c * p, 0.0) if f > 0 else \
                min(f + c * push[jx, jy], 0.0)
        return t

    for sweep in range(3000):
        most = 0.0
        for ix in range(nx):
            for iy in range(ny):
                z0, p0 = h[ix, iy], push[ix, iy]
                if start[ix, iy] + inflow(ix, iy, 0.0, 0.0) > 0:
                    z = 0.0
                    p = bisect(lambda p: -start[ix, iy] -
                               inflow(ix, iy, 0.0, p), 0.0, 1e2, 45)
                else:
                    p = 0.0
                    z = bisect(lambda z: z - start[ix, iy] -
                               inflow(ix, iy, z, 0.0), -30.0, 0.0, 45)
                h[ix, iy], push[ix, iy] = z, p
                most = max(most, abs(z - z0), abs(p - p0))
        if most < 1e-8:
            break
    old = sharp()
    r = W.move_by_waves(top, s, dx, time, 0.0, lambda b: F.wave_sources(
        b, dx, 0.0, 0.0, groups, settings()), [0.25], 0.1, max_change=1e3,
        first_step=time, edges=CLOSED)
    W.SETTLED = old
    big = np.abs(h - start).max()
    check(r['steps'] == 1 and (push > 1e-3).sum() > 5 and most < 1e-8,
          f'{sweep + 1} sweeps; {(push > 1e-3).sum()} of {nx * ny} cells full')
    below(np.abs(top - h).max() / big, limit(1e-5, 2e-5), 'sea level limit, '
          f'largest change {big:.2f} m: error over it')


def against_others():
    direct()
    direct(PINNED)
    direct(('closed', 'pinned', 'closed', 'pinned'))
    direct(('pinned', 'ghost', 'ghost', 'pinned'), 0.1)
    # The ghost edge where the waves come in fills (test 20), up to the sea
    # within 1 ka, so a tenth of it
    direct(('ghost',) * 4, 0.1)
    full_cells()
    two_sizes()


# 9 --------------------------------------------------------------------------

def coast():
    """Slope 0.01 with 10 m of land, 2 m waves of 8 s, 20 ka"""
    length, land = 8000.0, 10.0

    def shore(x, z):
        i = np.max(np.where(z < -0.05)[0])
        return x[i] - z[i] / (z[i + 1] - z[i]) * (x[i + 1] - x[i])

    for factor in (0.01, 0.1):
        ref = None
        for dx in (50.0, 100.0, 200.0):
            n = int(length / dx)
            x = (np.arange(n) + 0.5) * dx
            z = (x - (length - land / 0.01)) * 0.01
            top, s = bed(np.repeat(z[:, None], 3, 1), [1.0], 40.0)
            before, wet = top.sum(dtype=float), top < 0
            # A profile: its sides are planes of symmetry, closed. Ghost
            # sides on a strip of three cells let the small drift along it
            # in and out (0.06 m of bed in 20 ka at 200 m)
            r = move(top, s, dx, 20.0, [group([[270, 1.0, 8.0]], 1, factor)],
                     [0.25], 10, edges=PROFILE)
            z = top[:, 1].astype(float)
            high = max(0.0, float(top[wet].max()))
            kept = abs(top.sum(dtype=float) - before +
                       through(r, dx).sum()) / abs(before)
            moved = abs(shore(x, z) - (length - land / 0.01))
            ok = high < W.SEA_SETTLED and kept < limit(1e-12, 1e-6) and \
                r['short'] == 0 and moved > 2 * dx
            text = f'sed_factor {factor:g}, {dx:g} m: shore at ' \
                f'{shore(x, z):.0f} m, {r["updates"]} updates, wet cells ' \
                f'to {high:.3f} m above the sea (limit {W.SEA_SETTLED:g}), ' \
                f'shore moved by {moved:.0f} m (limit above {2 * dx:g}), ' \
                'volume ' \
                f'balance with the edges {kept:.0e}'
            if ref is None:
                ref = x, z
            else:
                e = np.abs(z - np.interp(x, *ref)).mean()
                d = abs(shore(x, z) - shore(*ref))
                ok = ok and e < 0.15 and d <= dx
                text += f'; from 50 m: shore {d:.0f} m, bed {e:.3f} m ' \
                    '(limits: a cell, 0.15)'
            check(ok, text)


# 10 -------------------------------------------------------------------------

def islands(n=30, dx=200.0, thick=2.0, seed=1, shares=(.3, .3, .2, .2),
            ncopy=1):
    rng = np.random.default_rng(seed)
    x = (np.arange(n) + 0.5) / n
    X, Y = np.meshgrid(x, x, indexing='ij')
    top = -40 + 50 * X + 36 * np.exp(-((X - .4) ** 2 + (Y - .5) ** 2) /
                                     0.06 ** 2) + rng.normal(0, .5, X.shape)
    cover_ = np.where(rng.random(X.shape) < .3, 0, thick)
    f = np.repeat(np.array(shares) / ncopy, ncopy)
    return bed(top, f, cover_, ncopy=ncopy)


MANY = [group([[270, 1., 8.], [225, .7, 7.]], .45),
        group([[300, 2., 11.]], .05)]
FOUR = (0.8, 0.25, 0.1, 0.01)


def map_with_islands():
    for thick in (2.0, 20.0):
        top, s = islands(thick=thick)
        first, wet = top.astype(float), top < 0
        m0, c0 = mass(s), cover(s, top.shape)
        seen = []
        r = move(top, s, 200.0, 0.1, MANY, FOUR, 2, seen=seen,
                 edges=PINNED)
        seen.append(top.astype(float))
        now = cover(s, top.shape)
        change = top - first
        worn = now - c0 - change  # Rock that became sediment
        tol = limit(1e-9, 2e-4)
        check(s.store.min() >= 0, f'cover {thick:g} m: no negative '
              f'thickness; {r["updates"]} updates, {r["steps"]} steps, bed '
              f'changed by up to {np.abs(change).max():.1f} m')
        out = through(r, 200.0)
        below(abs(change.sum() + out.sum()) / np.abs(change).sum(),
              limit(1e-11, 1e-6), f'volume with {out.sum():.1f} m out over '
              'the edges, over volume moved')
        below(max(0.0, -worn.min()), tol, 'rock does not grow (m)')
        # Rock has the shares of the bed: each size gains its part of it
        gain = mass(s) - m0 - worn.sum() * s.basement.astype(float) + out
        below(np.abs(gain).max() / r['moved'], limit(1e-11, 1e-6),
              'mass of each size over volume moved')
        check(top[wet].max() < W.SEA_SETTLED, 'highest cell that was under '
              f'water {top[wet].max():.3f} m above the sea (limit '
              f'{W.SEA_SETTLED:g})')
        film = ((now > 0) & (now < 1e-9)).sum()
        check(film == 0 and (now == 0).sum() > 0 if thick < 5 else film == 0,
              f'{(now == 0).sum()} cells of bare rock with exactly nothing, '
              f'{film} with a film')
        # A cell on land that is worn below the sea can fill up again
        check(all((b[a >= 0] <= a[a >= 0] + limit(0, 1e-5)).all()
                  for a, b in zip(seen, seen[1:])),
              'land gains nothing between two computations of the waves')
        check((top[~wet] <= np.maximum(first[~wet], W.SEA_SETTLED)).all(),
              'land worn below the sea fills up to SEA_SETTLED above it at '
              'most')
        check(r['short'] == 0, 'the lower limit was not reached')


def sorting():
    """Coarse sand stays nearer the shore than fine sand and mud"""
    dx, n = 100.0, 60
    x = (np.arange(n) + 0.5) * dx
    z = (x - 5000.0) * 0.012
    top, s = bed(np.repeat(z[:, None], 9, 1), [.25] * 4, 20.0)
    sizes = [1.0, 0.4, 0.15, 0.02]
    before = s.store.sum(1, dtype=float)
    move(top, s, dx, 5.0, [group([[270, 1., 8.]], 1, 0.02)], sizes, 5)
    change = (s.store.sum(1, dtype=float) - before).reshape(9, n, 4).sum(0)
    came = np.maximum(change, 0)
    far = 5000.0 - (came * x[:, None]).sum(0) / came.sum(0)
    check((np.diff(far) > 0).all(), 'mean distance of the deposits from the '
          'first shore, ' + ', '.join(f'{d:.0f} m ({g:g} mm)'
                                      for d, g in zip(far, sizes)))


def maps():
    map_with_islands()
    sorting()
    states_of_the_solver()


def states_of_the_solver():
    """Places where a step could not be solved, or only in very short steps"""
    groups = [group([[270, 1., 8.]], 1, 0.02)]
    top, s = bed(np.repeat(-8 + 0.25 * np.arange(36)[:, None], 9, 1),
                 [0.5, 0.5], 20.0)
    top[30:, :] = -0.3
    top[33, 4] = 0.0215  # Under water at the start and by now a little above
    # the sea, more than a step allows
    wet = np.ones(top.shape, bool)
    src = F.wave_sources(np.minimum(top, -0.3).astype(float), 100.0, 0.0, 0.0,
                         groups, settings())
    r = W.transport_rates(src, [0.25, 0.1])
    lengths, highest = [1e-9, 1e-7, 1e-5, 1e-3], []
    for length in lengths:  # Each from the same start
        made = W._Bed(top, s, 100.0, 0.0, 0.1)
        solved, new = made.try_step(length, wet, r, r[1:], math.inf)
        highest.append(new[33, 4] if solved else math.inf)
    check(max(highest) <= 0.0215 + 1e-6, 'a cell 0.0215 m above the sea: '
          'steps of ' + ', '.join(f'{x:g}' for x in lengths) + ' ka leave it '
          'at ' + ', '.join(f'{x:.4f}' for x in highest) + ' m')

    # A pressure of 600 m that holds nothing back is given up in one go: the
    # cell lies above its neighbours, which send nothing
    top = np.full((7, 7), -6.0)
    top[3, 3] = -0.01
    top, s = bed(top, [1.0], 20.0)
    k = np.full((1, 7, 7), 1e5)
    zero = np.zeros((1, 7, 7))
    made = W._Bed(top, s, 100.0, 0.0, 0.1)
    at = made.h.copy()
    at[3, 3] = 600.0
    wet = np.ones((7, 7), bool)
    still = (k, zero, zero), (zero, zero)
    made._differ(at, wet, *still, 0.01, 1e-6)
    made._settle(np.array([3 * 7 + 3]), at, wet, *still, 0.01, 1e-6)
    check(-6 < at[3, 3] < 0, 'a pressure that holds nothing back ends at once:'
          f' h* from 600 to {at[3, 3]:.2f} m')

    # The surface a step ends with is the one that was judged, with balances
    # solved to the end, however roughly they are solved on the way
    old = W.ROUGH
    worst, high, steps = 0.0, 0.0, 0
    for W.ROUGH in (old, 100.0):
        top, s = islands(thick=2.0)
        wet = top < 0
        r = W.transport_rates(F.wave_sources(top.astype(float), 200.0, 0.0,
                              0.0, MANY, settings()), FOUR)
        made = W._Bed(top, s, 200.0, 0.0, 0.1)
        for part in (1e-3, 2e-3, 4e-3, 4e-3):
            if not made.try_step(part, wet, r, r[1:], math.inf)[0]:
                continue
            made.take_step()
            steps += 1
            worst = max(worst, np.abs(made.h - np.where(
                wet, np.minimum(made.at, 0.0), made.at)).max())
            high = max(high, made.h[wet].max())
    W.ROUGH = old
    check(steps >= 6 and worst <= W.SETTLED and high <= W.SEA_SETTLED,
          f'{steps} steps: at most {worst:.3f} m from h* (limit '
          f'{W.SETTLED:g}), {high:.3f} m above the sea (limit '
          f'{W.SEA_SETTLED:g})')


# 11 -------------------------------------------------------------------------

def factors():
    def go(groups, **kw):
        top, s = islands(n=20)
        first = top.copy(), s.store[:, :s.count].copy()
        old = sharp(1e-8)
        r = move(top, s, 200.0, 0.02, groups, FOUR, **kw)
        W.SETTLED = old
        return top, s.store[:, :s.count].copy(), r, first

    a = go([group([[270, 1., 8.]], 0.5, 0.2)])
    moved = np.abs(a[0] - a[3][0]).max()
    check(moved > 0.05, f'the bed changes by up to {moved:.2f} m')
    b = go([group([[270, 1., 8.]], 1.0, 0.1)])
    below(np.abs(a[0] - b[0]).max(), limit(1e-6, 1e-4),
          'half the time, twice the sed_factor: the same bed (m)')
    c = go([group([[270, 1., 8.]], 0.25, 0.2),
            group([[270, 1., 8.]], 0.25, 0.2)])
    below(np.abs(a[0] - c[0]).max(), limit(1e-6, 1e-4),
          'a group as two of half the time: the same bed (m)')
    d = go([group([[270, 1., 8.]], 0.5, 0.1)], efficiency=0.02)
    below(np.abs(a[0] - d[0]).max(), limit(1e-6, 1e-4),
          'half the sed_factor, twice the efficiency: the same bed (m)')
    for name, g in (('sed_factor 0', group([[270, 1., 8.]], 1.0, 0.0)),
                    ('factor 0', group([[270, 1., 8.]], 0.0, 1.0)),
                    ('height 0', group([[270, 0., 8.]], 1.0, 1.0))):
        e = go([g])
        check(np.array_equal(e[0], e[3][0]) and
              np.array_equal(e[1], e[3][1]), f'{name}: the same bytes')
    top, _ = islands(n=20)
    top = top.astype(float)
    e = [F.wave_energy(F.wave_sources(top, 200.0, 0.0, 0.0, [group(
        [[270, 1., 8.]], f, 0.1)], settings()), top.shape)
        for f in (1.0, 0.25)]
    below(np.abs(e[1]['height'] - e[0]['height']).max(), 1e-15,
          'factor does not change the height (m)')
    below(np.abs(e[1]['dissipation'] - 0.25 * e[0]['dissipation']).max(),
          1e-9, 'it multiplies the energy (W/m2)')


# 12 -------------------------------------------------------------------------

def turned():
    # A short time: differences of rounding grow with the sorting of the bed
    old = sharp(1e-8)
    sizes = FOUR
    src = [[270, 1., 8.], [225, .7, 7.]]
    top, s = islands(n=20)
    first = top.astype(float)
    move(top, s, 200.0, 0.001, [group(src, 0.5)], sizes)
    moved = np.abs(top - first).max()
    check(moved > 0.01, f'the bed changes by up to {moved:.3f} m')
    # x becomes y: from the azimuth a to 90 - a
    t2, _ = islands(n=20)
    c2 = np.random.default_rng(1)
    c2.normal(0, .5, t2.shape)
    thin = np.where(c2.random(t2.shape) < .3, 0, 2.0)
    t2, s2 = bed(t2.T, [.3, .3, .2, .2], thin.T)
    move(t2, s2, 200.0, 0.001, [group([[90 - a, h, p] for a, h, p in src],
                                      0.5)], sizes)
    below(np.abs(top - t2.T).max(), limit(1e-6, 1e-4),
          'grid with x and y changed over: the same bed (m)')
    # Sizes in another order
    t3, _ = islands(n=20)
    t3, s3 = bed(t3, [.2, .2, .3, .3], thin)
    move(t3, s3, 200.0, 0.001, [group(src, 0.5)], sizes[::-1])
    below(np.abs(top - t3).max(), limit(1e-6, 1e-4),
          'sizes in the opposite order: the same bed (m)')
    # Copies
    t4, s4 = islands(n=20, ncopy=3)
    move(t4, s4, 200.0, 0.001, [group(src, 0.5)], sizes)
    W.SETTLED = old
    below(np.abs(top - t4).max(), limit(1e-6, 1e-4),
          'three copies of each class: the same bed (m)')
    lay = s4.store[:, :s4.count].reshape(s4.store.shape[0], -1, 4, 3)
    below(np.abs(lay - lay[..., :1]).max(), limit(1e-9, 1e-4),
          'the copies stay equal (m)')
    below(np.abs(lay.sum((1, 3)) -
                 s.store[:, :s.count].sum(1)).max(), limit(1e-6, 1e-4),
          'their sum is the class (m)')


# 13 -------------------------------------------------------------------------

def odd_grids():
    g = [group([[250, 1., 8.]])]
    for name, z in (('dry', np.full((8, 7), 5.0)),
                    ('deep water', np.full((8, 7), -400.0)),
                    ('at sea level', np.zeros((8, 7)))):
        top, s = bed(z + 0.01 * np.arange(7), [.5, .5], 3.0)
        before = top.copy(), s.store.copy()
        r = move(top, s, 100.0, 1.0, g, [0.3, 0.1])
        check((name == 'at sea level' or np.array_equal(top, before[0]) and
               np.array_equal(s.store, before[1])) and
              np.isfinite(top).all(), f'{name}: {r["steps"]} steps')
    for shape in ((1, 1), (1, 40), (40, 1)):
        z = np.linspace(-12, 2, shape[0] * shape[1]).reshape(shape)
        top, s = bed(z, [.5, .5], 3.0)
        a = top.sum(dtype=float)
        r = move(top, s, 100.0, 1.0, g, [0.3, 0.1])
        moved = np.abs(top - z).max()
        # Rounding: of the sum, and of all that passed over the edges
        check(abs(top.sum(dtype=float) - a + through(r, 100.0).sum()) <
              limit(1e-11 + 1e-15 * r['moved'], 1e-4) and
              (shape == (1, 1) or moved > 0.1) and np.isfinite(top).all(),
              f'{shape[0]} x {shape[1]} cells: '
              f'volume kept with the edges, {r["steps"]} steps, bed changed '
              f'by up to {moved:.2f} m')
    # Cells that end a hair's breadth under the sea
    z = beach(0.02, 100.0, 12.0, 5)
    z = z[::-1]  # Deep water to the west, where the waves come from
    z[1:4, 1:4] = -np.array([3e-21, 1e-100, 1e-253])
    w = F.wave_energy(F.wave_sources(z, 100.0, 0.0, 0.0, g, settings()),
                      z.shape)
    check(all(np.isfinite(w[k]).all() for k in w) and w['height'].max() > 1,
          'films of water of 1e-253 m: the waves have values')
    # A share of 1e-321 grows to a true one without becoming infinite
    sent = np.array([[0.0, 1.0, 2e-321]])
    W._follow(np.array([0]), (1, 1), np.array([[0.0, 0.0, -0.1, 0.1]]), 1.0,
              1, sent)
    check(np.isfinite(sent).all() and abs(sent.sum() - 1.0) < 0.2,
          'a share of 1e-321 stays a number')
    # Nothing leaves a grid that waves press against its edge
    top, s = bed(np.full((20, 20), -6.0), [1.0], 20.0)
    a = top.sum(dtype=float)
    move(top, s, 100.0, 1.0, g, [0.2], edges=CLOSED)
    below(abs(top.sum(dtype=float) - a), limit(1e-10, 1e-3),
          f'closed edges, bed from {top.min():.1f} to {top.max():.1f} m: '
          'change of volume (m)')


# 14 -------------------------------------------------------------------------

def updates():
    counts = []
    for most in (2.0, 1.0, 0.5):
        seen = []
        top, s = islands(n=20)

        def waves(h, seen=seen):
            seen.append(h.copy())
            return F.wave_sources(h, 200.0, 0.0, 0.0, MANY, settings())
        r = W.move_by_waves(top, s, 200.0, 0.05, 0.0, waves, FOUR, 0.1,
                            max_change=most, min_step=1e-7, edges=PINNED)
        seen.append(top.astype(float))
        change = max(np.abs(b - a).max() for a, b in zip(seen, seen[1:]))
        counts.append(r['updates'])
        check(change <= most + 1e-6 and r['short'] == 0 and
              len(seen) == r['updates'] + 1, f'max_change {most:g} m: '
              f'{r["updates"]} updates, bed changed by at most {change:.3f} '
              'm between two')
    check(counts[0] < counts[1] < counts[2], 'smaller max_change, more '
          'updates')
    top, s = islands(n=20)
    r = move(top, s, 200.0, 0.05, MANY, FOUR, max_change=0.25, min_step=0.2,
             edges=PINNED)
    check(0 < r['updates'] <= 5 and r['short'] > 0, 'shortest time a fifth '
          f'of the step: {r["updates"]} updates, {r["short"]} times too late')


# 15 -------------------------------------------------------------------------

def with_drift():
    g = [group([[270, 1., 8.]])]
    out = []
    for onshore in (True, False):
        top, s = bed(np.full((30, 5), -6.0), [1.0], 20.0)
        # Closed: over open edges the drift passes a flat bed
        move(top, s, 100.0, 0.5, g, [0.2], onshore=onshore, edges=CLOSED)
        out.append(np.ptp(top))
    check(out[0] > 0.5 and out[1] == 0, f'flat bed: moved by {out[0]:.1f} m '
          f'with the onshore part, {out[1]:.1f} m without it')
    x = np.arange(40)
    z = np.repeat((-20 + 0.4 * x)[:, None], 5, 1) + \
        np.where(x == 20, 2.0, 0.0)[:, None]
    top, s = bed(z, [1.0], 20.0)
    # Closed: the profile ends under water at both edges
    move(top, s, 100.0, 0.5, g, [0.2], onshore=False, edges=CLOSED)
    below(top.max() - z.max(), limit(1e-9, 1e-5), 'down the slope only: no '
          'new highs (m)')
    check(top[20].max() < z[20].max() - 0.1 and
          top[0].min() > z[0].min() + 0.01, 'the bed is levelled: the bump '
          f'{(top - z)[20].max():.2f} m, the deep edge '
          f'{(top - z)[0].min():+.2f} m')


# 16 -------------------------------------------------------------------------

def scenario():
    top, s = islands(n=20)
    r = move(top, s, 200.0, 0.01, MANY, FOUR, 2)
    e = F.wave_energy(F.wave_sources(top, 200.0, 0.0, 0.0, MANY, settings()),
                      top.shape)
    out = {'top': top, 'store': s.store[:, :s.count],
           'height': e['height'], 'energy': e['dissipation'],
           'counts': np.array([r['updates'], r['steps']])}
    # An uneven coast with strips outside its edges, and with pinned edges
    for name in ('open', 'pinned'):
        top, s = bed(uneven(n=24), [0.4, 0.6], 20.0)
        r = move(top, s, 100.0, 0.005, [group([[120, 1.0, 8.0]], 1, 0.05)],
                 [0.25, 0.02], 2, edges=(name,) * 4)
        out.update({name: top, name + ' layers': s.store[:, :s.count],
                    name + ' edges': np.asarray(r['edges'])})
        if name == 'open':
            out['strips'] = np.array(r['wide'])
    return out


def with_and_without_numba():
    if not HAVE_NUMBA:
        print('         numba is not there')
        return
    mine = scenario()
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, 'r.npz')
        r = subprocess.run([sys.executable, os.path.abspath(__file__),
                            '--no-numba', '--scenario', path])
        check(r.returncode == 0, 'the run without numba')
        with np.load(path) as f:
            same = all(np.array_equal(mine[k], f[k]) for k in mine)
            worst = max(np.abs(mine[k] - f[k]).max() for k in mine)
    check(same and mine['strips'].max() > 0, 'the same bits in all maps '
          f'(difference {worst:.2e}, {int(mine["counts"][1])} steps), also '
          'with cells outside open edges and with pinned edges')


# 17 -------------------------------------------------------------------------

BASE = '''
[grid]
cellside = 100
[bathymetry]
{ bathymetry }
[sediments]
diameters = [0.3, 0.08]
base_fractions = [0.5, 0.5]
[time]
start = 0
step_duration = 0.5
step_count = 4
sealevel_curve = [[0, 0], [2, 1]]
'''
WAVE = '[[wave]]\nsources = [[300, 0.8, 7], [240, 0.5, 6]]\n' \
    'factor = 0.5\nsed_factor = 0.02\n'


def run_file(folder, text, name='r', rock=False):
    n, m = 22, 12
    rows = ', '.join('[' + ', '.join(
        f'{-14 + 1.1 * ix + 1.5 * math.sin(1.3 * ix * iy):.3f}'
        for ix in range(n)) + ']' for iy in range(m))
    detail = '[wave_fronts]\ntransport = "shoreface"\n'
    if '[wave_fronts]\n' in text:
        text = text.replace('[wave_fronts]\n', detail)
    elif '[[wave]]' in text:
        text += detail
    text = f'output = "{os.path.join(folder, name)}.gridb"\n' + BASE.replace(
        '{ bathymetry }', f'values = [{rows}]') + text
    path = os.path.join(folder, name + '.toml')
    with open(path, 'w') as f:
        f.write(text)
    return path


def keys():
    w = '[[wave]]\nsources = [[270, 1, 8]]\n'
    fronts = w + 'factor = 1\n[wave_fronts]\n'
    words = '"irregular", "limit" or a number'
    bad = [(w + f'factor = {x}\n', want) for x, want in (
        ('1.5', '0 to 1'), ('-0.1', '0 or more'), ('nan', ''), ('inf', ''),
        ('"1"', 'must be a number'), ('[1]', 'must be a number'))]
    bad += [(w + f'factor = 1\nsed_factor = {x}\n', want) for x, want in (
        ('-1', '0 or more'), ('nan', ''), ('inf', ''),
        ('"a"', 'must be a number'))]
    bad += [(f'[[wave]]\nfactor = 1\nsources = {x}\n', want) for x, want in (
        ('[[270, -1, 8]]', 'amplitude must be 0'),
        ('[[270, 1, 0]]', 'period must be above 0'),
        ('[[270, 1, -8]]', 'period must be above 0'),
        ('[[270, nan, 8]]', ''), ('[[270, 1]]', ''), ('"a"', ''))]
    bad += [('[[wave]]\nfactor = 1\n', 'needs sources')]
    bad += [(fronts + f'breaking = {x}\n', words) for x in (
        '"sharp"', '""', '-0.1', '0.2', 'true', '[0.142]')]
    bad += [(fronts + f'breaking = {x}\n', '') for x in ('nan', 'inf')]
    for key, above in (('breaker_index', True), ('max_change', True),
                       ('transport_efficiency', False)):
        bad += [(fronts + f'{key} = {x}\n', want) for x, want in (
            ('-1', 'above 0' if above else 'at least 0'), ('nan', ''),
            ('inf', ''), ('"a"', 'must be a number'))]
        if above:
            bad.append((fronts + f'{key} = 0\n', 'above 0'))
    bad += [(fronts + 'transport_efficiency = 1.1\n', 'at most 1'),
            (fronts + 'breaking = "limit"\nbreaker_index = 0.7\n',
             'breaker_index is for'),
            (fronts + 'breaking = 0.1\nbreaker_index = 0.7\n',
             'breaker_index is for'),
            (fronts + 'braking = 0.1\n', 'braking'),
            (w + 'factor = 1\nsedfactor = 1\n', 'sedfactor')]
    with tempfile.TemporaryDirectory() as d:
        for text, want in bad:
            path = run_file(d, text)
            message = ''
            try:
                read_run(path)
            except InputError as e:
                message = str(e)
            except Exception as e:  # noqa: BLE001
                print(f'         {type(e).__name__}: {e}')
            given = message.replace(d + os.sep, '')
            check(bool(message) and want in message and 'r.toml' in message
                  and any(c.isdigit() for c in given),
                  given or f'no message for {text!r}')
        for text, limit_, gamma in (
                ('', None, None), ('breaking = "irregular"\n', None, None),
                ('breaking = "limit"\n', 0.142, None),
                ('breaking = 0.142\n', 0.142, None),
                ('breaking = 0.1\n', 0.1, None), ('breaking = 0\n', 0, None),
                ('breaker_index = 0.73\n', None, 0.73)):
            f = read_run(run_file(d, fronts + text)).wave_fronts
            check((f.limit is None) == (limit_ is None) and
                  (limit_ is None or abs(f.limit - limit_) < 1e-7) and
                  (f.breaker_index is None) == (gamma is None),
                  f'{text.strip() or "nothing"}: ' +
                  ('irregular waves' if limit_ is None else
                   f'sharp limit {limit_:g}'))
        c = read_run(run_file(d, w + 'factor = 1\n' + w +
                              'factor = 1\nsed_factor = 0.3\n'))
        check([round(float(g.sed_factor), 6) for g in c.waves] == [0, 0.3],
              'sed_factor: for its own group, 0 if left out')
        f = read_run(run_file(d, w + 'factor = 1\n')).wave_fronts
        check(abs(f.transport_efficiency - 0.01) < 1e-9 and f.max_change == 1
              and f.limit is None, 'without [wave_fronts]: the defaults')


# 18 -------------------------------------------------------------------------

def sedarch(*args):
    r = subprocess.run([sys.executable, '-m', 'sedarch', *args], cwd=ROOT,
                       capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def result(path):
    from sedarch.io.result_file import read_result
    r = read_result(path)
    a = r.layers[-1]
    thick = sum(np.stack([np.asarray(x, float) for x in y.sed], 2)
                for y in r.layers if y.sed)
    return np.asarray(a.surface, float), thick, a.maps


def whole_runs():
    with tempfile.TemporaryDirectory() as d:
        def go(name, text, *args):
            path = run_file(d, text, name)
            code, log = sedarch(*args, path)
            check(code == 0 and ' nan' not in log.lower(),
                  f'{name}: goes to the end' if not code else log[-600:])
            return result(os.path.join(d, name + '.gridb')), log, path

        rest, _, _ = go('none', '')
        a, log, _ = go('a', WAVE)
        check('Battjes and Janssen' in log and '50 % of the time' in log,
              'the log tells how waves break and the share of the time')
        row = log.split('\n  waves  ')[-1].split()
        n = int(log.split('waves were computed ')[1].split()[0])
        check(n >= 8 and int(row[0]) == 4, f'[stability]: {row[0]} calls, '
              f'{row[1]} sub-steps; waves computed {n} times')
        check(np.abs(a[0] - rest[0]).max() > 0.05, 'the waves move the bed '
              f'by up to {np.abs(a[0] - rest[0]).max():.2f} m')
        with open(os.path.join(d, 'a.gridb'), 'rb') as f:
            raw = f.read()
        check(all(k in raw for k in (b'WAVE_ERG_MAP', b'WAVE_ERGVX_MAP',
                                     b'WAVE_ERGVY_MAP', b'WAVE_HEIGHT')),
              'the maps of the waves are in the file')
        out = float(log.split('over the open grid edges')[1].split(
            'in all ')[1].split()[0]) * 1e9 / 100.0 ** 2
        below(abs((a[0] - rest[0]).sum() + out) / np.abs(a[0] - rest[0]).sum(),
              limit(1e-5, 1e-4), f'volume with {out:.2f} m out over the '
              'edges (from the file and the log), over volume moved')
        b, _, _ = go('b', WAVE + '[wave_fronts]\nbreaking = "irregular"\n'
                     'transport_efficiency = 0.01\nmax_change = 1\n')
        check(np.array_equal(a[0], b[0]), '[wave_fronts] with the defaults: '
              'the same')
        c, _, _ = go('c', WAVE.replace('0.02', '0'))
        check(np.array_equal(c[0], rest[0]) and np.array_equal(
            c[1], rest[1]), 'sed_factor = 0: the bed of the run without '
            'waves')
        c, _, _ = go('c2', WAVE + '[wave_fronts]\nbreaking = "limit"\n')
        e, _, _ = go('c3', WAVE + '[wave_fronts]\nbreaking = 0.142\n')
        check(np.array_equal(c[0], e[0]) and not np.array_equal(c[0], a[0]),
              '"limit" and 0.142: the same, another result than irregular')
        # Sources
        land = '[provenance]\nbasement = "old_land"\npelagic = "rain"\n' \
            '[pelagic]\nrate = 0.01\ncomposition = [0, 1]\n'
        weak = WAVE.replace('0.02', '0.0005')  # No branch of the solver hangs
        # on the last digits then
        p, _, _ = go('p', weak + land)
        q, _, _ = go('q', weak + land.split('"rain"\n')[1])
        below(np.abs(p[0] - q[0]).max(), limit(1e-5, 1e-3),
              'with sources: the same surface (m)')
        # Currents fed with the energy of the waves
        cur = '[wave_currents]\nfactor = {}\nsed_factor = 1000\n'
        c, _, _ = go('cur', WAVE + cur.format(0.1))
        check(np.isfinite(c[0]).all() and not np.array_equal(c[0], a[0]) and
              np.abs(c[2]['WAVE_CUR_VY_MAP']).max() > 0,
              'wave currents move sediment')
        half, _, _ = go('half', WAVE.replace('factor = 0.5', 'factor = 0.25')
                        .replace('0.02', '0') + cur.format(0.1))
        full, _, _ = go('full', WAVE.replace('0.02', '0') + cur.format(0.1))
        r = np.abs(half[2]['WAVE_CUR_VY_MAP']).max() / \
            np.abs(full[2]['WAVE_CUR_VY_MAP']).max()
        check(0.35 < r < 0.65, f'half the time: {r:.2f} of the current')
        # Onshore drift
        c, log, _ = go('drift', WAVE + '[wave_fronts]\nonshore_efficiency = '
                       '1e-5\n')
        check('onshore drift carried' in log and np.isfinite(c[0]).all(),
              'with the onshore drift')
        # Restart, with sub-steps of [structure]
        more = '[checkpoint]\nevery = 1\nkeep = "all"\n' \
            '[[dispersion]]\ndiffusivity = 20\n'
        fault = '[structure]\nsubsteps = 3\n[[tectonics]]\nfactor = 1\n' \
            'map = { values = [' + ', '.join('[' + ', '.join(
                '0.3' if x < 8 else '-0.1' for x in range(22)) + ']'
                for _ in range(12)) + '] }\n'
        for name, text in (('r', WAVE + cur.format(0.1) + more),
                           ('f', WAVE + more + fault)):
            _, log, path = go(name, text)
            out = os.path.join(d, name + '.gridb')
            if name == 'f':
                check(log.split('\n  waves  ')[-1].split()[0] == '12',
                      '4 steps of 3 [structure] sub-steps: 12 calls')
            with open(out, 'rb') as f:
                whole = f.read()
            code, log2 = sedarch('--restart', os.path.join(
                d, name + '_2.ckpt'), path)
            with open(out, 'rb') as f:
                again = f.read()
            check(code == 0 and whole == again, 'restart after step 2: the '
                  'same bytes')
            check(log.split('waves were computed ')[1].split()[0] ==
                  log2.split('waves were computed ')[1].split()[0],
                  'and the same number of wave computations')
        # The bed outside the open edges goes on from step to step, and over a
        # restart
        code = '''import sys
from sedarch.model import processes as P
from sedarch.cli import main
old, last = P.move_by_waves, []
def seen(*args, **kw):
    was = kw['outside']
    print('\\nSTRIP', was is not None, not last or was is last[-1],
          max(was.wide) if was else 0, file=sys.stderr)
    r = old(*args, **kw)
    last.append(r['outside'])
    return r
P.move_by_waves = seen
sys.exit(main(sys.argv[1:]))'''
        path = run_file(d, WAVE + '[checkpoint]\nevery = 1\nkeep = "all"\n',
                        'strip')
        for args, first in (((path,), 'False'),
                            (('--restart', os.path.join(d, 'strip_2.ckpt'),
                              path), 'True')):
            p = subprocess.run([sys.executable, '-c', code, *args], cwd=ROOT,
                               capture_output=True, text=True)
            got = [q.split()[1:] for q in p.stderr.splitlines()
                   if q.startswith('STRIP')]
            check(p.returncode == 0 and len(got) >= 2 and got[0][0] == first
                  and all(q[1] == 'True' for q in got) and all(
                      q[0] == 'True' and int(q[2]) > 0 for q in got[1:]),
                  'the bed outside the edges is kept from call to call'
                  + (', and over a restart' if first == 'True' else '') +
                  f': {len(got)} calls' + (p.stderr[-400:] if p.returncode
                                           else ''))
        # Warning
        _, log, _ = go('warn', WAVE.replace('0.02', '1') +
                       '[wave_fronts]\nmax_change = 0.0005\n' + ''.join(
                           f'{e}_edge = "pinned"\n' for e in
                           ('west', 'east', 'south', 'north')))
        check('WARNING: waves:' in log, 'warning at the lower limit of the '
              'time between two computations of the waves')


# 19 -------------------------------------------------------------------------

def rivers_after_waves():
    """Thin sediment on rock: where waves take all of it nothing is left, so
    that rivers see bare rock"""
    top, s = islands(n=20, thick=0.02)
    before = cover(s, top.shape)
    move(top, s, 200.0, 0.1, MANY, FOUR, 2)
    now = cover(s, top.shape)
    gone = (before > 0) & (now == 0)
    film = (now > 0) & (now < 1e-9)
    check(gone.sum() > 10 and not film.any(), f'{gone.sum()} cells lost all '
          f'their sediment, {film.sum()} with a film')
    rivers = '[stream_power]\nerodibility = 5\nrunoff = 1\n' \
        'transport = 1e6\nsediment_erodibility = 3\n'
    pelagic = '[pelagic]\nrate = 0.02\ncomposition = [0, 1]\n'
    with tempfile.TemporaryDirectory() as d:
        wave = WAVE.replace('0.02', '0.5')
        path = run_file(d, pelagic + wave + rivers, 'w')
        code, log = sedarch(path)
        check(code == 0, 'run with rivers after waves' if not code else
              log[-500:])
        h, thick, _ = result(os.path.join(d, 'w.gridb'))
        left = thick.sum(2)
        check(np.isfinite(h).all() and thick.min() >= 0 and
              not ((left > 0) & (left < 1e-9)).any(),
              f'no film; {(left == 0).sum()} cells of bare rock')


# 20 -------------------------------------------------------------------------

def shoreline(z, dx):
    """Where each column (along x, land at large x) crosses the sea, m"""
    out = []
    for c in np.asarray(z, float).T:
        i = np.max(np.where(c < 0)[0])
        out.append((i + 0.5) * dx - c[i] / (c[i + 1] - c[i]) * dx)
    return np.array(out)


def grid_edges():
    # (a) A flat bed 6 m deep, waves of 1 m and 8 s come in over x = 0. Held
    # is the edge cell of a pinned edge only; an open one changes like the
    # cells inside (test 26)
    for edges in (PINNED, CLOSED):
        top, s = bed(np.full((10, 3), -6.0), [1.0], 40.0)
        r = move(top, s, 100.0, 1.0, [group([[270, 0.5, 8.0]], 1, 0.1)],
                 [0.25], edges=edges)
        edge = abs(float(top[0, 1]) + 6.0)
        name = edges[0] or 'closed'
        ok = edge < W.SETTLED if edges[0] else edge > 1.0
        check(ok, f'flat bed 6 m deep, 1 ka, {name} edges: the cell where '
              f'the waves come in changes by {edge:.3f} m (limit '
              f'{"below" if edges[0] else "above"} '
              f'{W.SETTLED if edges[0] else 1.0:g})')
    # (b), (c), (d) A straight coast, slope 0.01, waves from 30 degrees off
    # the normal, two sizes, 2 ka
    dx, ny = 100.0, 12
    x = (np.arange(60) + 0.5) * dx
    z = np.repeat(((x - 5000) * 0.01)[:, None], ny, 1)
    g = [group([[240, 1.0, 8.0]], 1, 0.1)]
    # The largest distance between two profiles is only a measure of the edges
    # on this small grid with pinned sides. With strips beside it the grid has
    # 36 columns, and 44 columns without strips differ as much (0.92 m; with
    # strips 0.90 m): whether a beach cell at sea level counts as under water
    # hangs on less than the 0.02 m the steps are solved to, and one cell
    # that does changes those before it. So for the strips the difference of
    # the whole bed is judged, against its change
    for edges in (('open', 'open', 'pinned', 'pinned'),
                  (True, True, True, True), (True, True, False, False)):
        top, s = bed(z, [0.6, 0.4], 40.0)
        m0 = mass(s)
        r = move(top, s, dx, 2.0, g, [0.3, 0.15], edges=edges)
        line = shoreline(top, dx)
        spread = np.ptp(line)
        if edges[2]:
            t = top.astype(float)
            apart = np.abs(t - t[:, ny // 2:ny // 2 + 1]).max()
            south, north = (float(r['edges'][d].sum()) for d in (2, 3))
            rms = math.sqrt(((t - t.mean(axis=1)[:, None]) ** 2).mean() /
                            ((t - z) ** 2).mean())
            if edges[2] == 'pinned':
                check(spread < 0.1 * dx and apart < 0.5, 'pinned side edges: '
                      'the coast stays straight, shoreline spread '
                      f'{spread:.2f} m (limit {0.1 * dx:g}), profiles at most '
                      f'{apart:.3f} m from the middle one (limit 0.5); '
                      'shoreline moved by '
                      f'{line.mean() - shoreline(z, dx).mean():.0f} m')
            below(rms, 0.05, f'side edges {r["rules"][2]}: rms difference '
                  'from the mean profile over the rms change of the bed '
                  f'(at most {apart:.3f} m from the middle profile)')
            gap = abs(south + north) / north
            check(south < 0 < north and gap < 0.01,
                  f'drift in over the south edge {-south:.4g} m3 and out over '
                  f'the north edge {north:.4g} m3: {gap:.2%} apart (limit '
                  '1 %)')
            gain = mass(s) - m0 + through(r, dx)
            below(np.abs(gain).max() / r['moved'], limit(1e-11, 1e-6),
                  'mass of each size with what crossed the edges, over the '
                  'volume moved')
            below(abs((t - z).sum() + through(r, dx).sum()) / r['moved'],
                  limit(1e-11, 1e-6), 'volume of the bed with what crossed '
                  'the edges, over the volume moved')
        else:
            check(spread > 3 * dx and not r['edges'][2:].any(),
                  f'closed side edges: the coast turns, shoreline spread '
                  f'{spread:.0f} m (limit above {3 * dx:g}); nothing crosses '
                  'them')
    # Along a steep coast hundreds of times more passes through the cells of
    # a pinned edge in a step than their mixing layer holds. It comes and goes
    # with the same shares and must not cost sweeps through the balances
    z = np.repeat((3.0 - 0.8 * np.arange(40.0))[:, None], 8, 1)
    top, s = bed(z, [0.5, 0.5], 40.0)
    most, balances = [0], W._balances

    def counted(*a):
        out = balances(*a)
        most[0] = max(most[0], out[0])
        return out

    W._balances = counted
    try:
        r = W.move_by_waves(
            top, s, dx, 1.0, 0.0, lambda h: F.wave_sources(
                h, dx, 0.0, 0.0, [group([[135, 1.0, 8.0]], 1.0, 1.0)],
                settings()), [0.25, 0.1], 0.1, max_change=1e3, first_step=1.0,
            edges=('closed', 'closed', 'pinned', 'pinned'))
    finally:
        W._balances = balances
    check(most[0] < W.SWEEPS and r['steps'] < 50, 'much drift through pinned '
          f'edges: {r["steps"]} steps (limit 50), at most {most[0]} sweeps '
          f'(limit {W.SWEEPS})')
    # Waves along the edge of a grid of one row: nothing moves out of the
    # row's ends along its axis but what the drift carries
    top, s = bed(np.full((1, 30), -5.0), [1.0], 20.0)
    r = move(top, s, dx, 1.0, g, [0.3])
    off = abs(top.sum(dtype=float) + 150.0 + through(r, dx).sum())
    check(np.isfinite(top).all() and off < limit(1e-9, 1e-4),
          'one row of open cells: volume balance with the edges')


# 21 -------------------------------------------------------------------------

def time_shares():
    flat = np.full((6, 4), -6.0)
    for groups, ok in (([group([[270, 1, 8], [0, 1, 8]], 0.5)], True),
                       ([group([[270, 1, 8]], 0.5),
                         group([[0, 1, 8]], 0.5)], True),
                       ([group([[270, 1, 8], [0, 0, 8]], 1)], True),
                       ([group([[270, 1, 8], [0, 1, 8]], 0.6)], False),
                       ([group([[270, 1, 8]], 0.7),
                         group([[0, 1, 8]], 0.4)], False)):
        share = sum(g.factor * (g.sources[1] > 0).sum() for g in groups)
        try:
            F.wave_sources(flat, 100.0, 0.0, 0.0, groups, settings())
            said = ''
        except ValueError as e:
            said = str(e)
        check(ok == (not said) and (ok or 'more than all of it' in said),
              f'sources take {share:g} of the time: ' +
              (said[:60] + '...' if said else 'accepted'))
    with tempfile.TemporaryDirectory() as d:
        path = run_file(d, WAVE.replace('factor = 0.5', 'factor = 0.6'))
        code, log = sedarch(path)
        check(code != 0 and 'more than all of it' in log and
              'ERROR: waves in step 1' in log, 'a run whose sources take 1.2 '
              'of the time stops in step 1 with that message')


# 22 -------------------------------------------------------------------------

def shore_rules():
    # The shore face between a cell under water (a) and one on land (b) a
    # cell (dx) apart: K_i = 1, S_i s = 0.02 towards the land
    dx, lam, k, v = 100.0, 1.0, 1.0, 0.02
    for rise, name in ((1.0, 'slope 0.01, below S_i'),
                       (3.0, 'slope 0.03, above S_i'),
                       (-0.5, 'land below the cell under water')):
        a, b = -1.0, -1.0 + rise
        f = W._one_face(a, b, True, False, k, k, k * v, k * v, k * v, k * v,
                        lam, dx, 0.0)[0]
        g = W._one_face(b, a, False, True, k, k, -k * v, -k * v, -k * v,
                        -k * v, lam, dx, 0.0)[0]
        want = min(-0.5 * lam * (k * rise - k * v * dx), 0.0)
        check(abs(f - want) < 1e-15 and abs(g + want) < 1e-15,
              f'shore face, {name}: {abs(f):g} m towards the sea (want '
              f'{abs(want):g}), the same with the cells changed over')
    # Waves along the shore or off it: the slope alone
    f = W._one_face(-1.0, 0.0, True, False, k, k, -k * v, -k * v, -k * v,
                    -k * v, lam, dx, 0.0)[0]
    check(abs(f + 0.5 * lam * k * 1.0) < 1e-15, 'waves off the shore: the '
          f'slope 0.01 alone moves {-f:g} m towards the sea')
    # Q in a surf zone: u1 = (1 - Q) 3 u0^2 / (4 c), eq. 7
    top = beach(0.01, 50.0, 12.0, 3)[::-1]
    d = 0.25e-3
    w = W.settling_speed(d)
    for name, set_ in (('irregular breaking', settings()),
                       ('the sharp limit', settings(limit=0.142))):
        src = F.wave_sources(top, 50.0, 0.0, 0.0, [group([[270, 1.0, 8.0]])],
                             set_)
        x = src[0].waves
        rk, rv, _ = (a[0] for a in W.transport_rates(src, [0.25]))
        on = (rk > 0) & (x['broken'] > 0.01)
        u, c = x['ubot'][on], x['celerity'][on]
        sh = np.sinh(x['wavenumber'][on] * x['depth'][on])
        u1 = (1 - x['broken'][on]) * 0.75 * u * u / c
        u2 = np.minimum(0.75 * u * u / (c * sh * sh), 0.25 * u)
        want = w / u ** 2 * (5 * u1 + 3 * u2)
        got = rv[on] / rk[on] / x['sx'][on]
        q = x['broken'][on]
        none = w / u ** 2 * (5 * 0.75 * u * u / c + 3 * u2)  # Q = 0
        # What (1 - Q) takes away, over the S_i of Q = 0. It was divided by
        # the S_i that is left before, which is no share of the whole: that
        # gave 21 % here (limit 20 %) and 221 % for the sharp limit. The same
        # slopes are 17 % and 69 % of the S_i of Q = 0, so the limit, which
        # only asks that the test can see (1 - Q) at all, is 10 % now
        half = 1 - want / none
        check(on.sum() > 3 and np.abs(got / want - 1).max() < 1e-9 and
              half.max() > 0.1, f'{name}: {on.sum()} cells with Q from '
              f'{q.min():.2f} to {q.max():.2f}; S_i as eq. 7 with (1 - Q) '
              f'within {np.abs(got / want - 1).max():.0e}; Q takes up to '
              f'{half.max():.0%} of the S_i of Q = 0 away (limit 10 %)')
        if set_.limit:
            full = q == 1.0
            check(full.any() and np.abs(got[full] - w / u[full] ** 2 * 3 *
                                        u2[full]).max() < 1e-12 * w,
                  f'{full.sum()} cells at the limit (Q = 1): no drift by u1')


# 23 -------------------------------------------------------------------------

def limits():
    """The limits of the solver, forced: each time one is reached it is
    counted and told"""
    for name, value, kind, words in (
            ('NEWTON_STEPS', 1, 'again', 'not settled after 1 Newton'),
            ('SWEEPS', 5, 'sweeps', 'stopped unsettled at 5 sweeps')):
        old = getattr(W, name)
        setattr(W, name, value)
        top, s = islands(n=20)
        r = W.move_by_waves(top, s, 200.0, 0.02, 0.0, lambda h: F.wave_sources(
            h, 200.0, 0.0, 0.0, MANY, settings()), FOUR, 0.1)
        setattr(W, name, old)
        said = [e for e in r['events'] if words in e[2]]
        again = sum(e[1] == 'again' for e in r['events'])
        check(len(said) > 0 and again == r['again'] and
              all(0 <= e[0] < 0.02 for e in r['events']),
              f'{name} = {value}: {len(said)} times "{words}", '
              f'{r["again"]} steps done again, each with its time')
    with tempfile.TemporaryDirectory() as d:
        path = run_file(d, WAVE)
        code = 'import sys, runpy; import sedarch.processes.wave_shoreface ' \
            'as W; W.NEWTON_STEPS = 2; sys.argv = ["sedarch", sys.argv[1]]; ' \
            'runpy.run_module("sedarch", run_name="__main__")'
        p = subprocess.run([sys.executable, '-c', code, path], cwd=ROOT,
                           capture_output=True, text=True)
        log = p.stdout + p.stderr
        lines = [x for x in log.split('\n') if x.startswith('  waves, step ')]
        total = int(log.split('step(s) of the solver')[0].split()[-1])
        told = sum('done again' in x for x in lines)
        check(p.returncode == 0 and total > 0 and told == total and
              ' ka: ' in lines[0] and 'not settled after 2 Newton' in log,
              f'a run with NEWTON_STEPS = 2: {len(lines)} lines with the '
              f'step and time, {total} steps done again in the summary')
        code = code.replace('W.NEWTON_STEPS = 2', 'W.SWEEPS = 5')
        p = subprocess.run([sys.executable, '-c', code, path], cwd=ROOT,
                           capture_output=True, text=True)
        log = p.stdout + p.stderr
        check(p.returncode != 0 and 'Traceback' not in log and
              'ERROR: waves in step 1, 0 to 0.5 ka: the movement' in log,
              'a run with SWEEPS = 5 that cannot go on stops with the step '
              'and time, without a traceback')


def edge_rules():
    """The rule open: offshore where an edge lies under water, but side
    where the coast crosses it, whichever way the waves go"""
    def rules(z, *azimuths):
        g = [group([[a, 0.6, 8.0]], 1.0 / len(azimuths), 0.1)
             for a in azimuths]
        return '/'.join(W.edge_rules(('open',) * 4, F.wave_sources(
            z, 100.0, 0.0, 0.0, g, settings())))

    flat = np.full((12, 12), -6.0)
    x, y = np.meshgrid(np.arange(12.0), np.arange(12.0), indexing='ij')
    land = 2.0 - x  # West of x = 200 m
    for name, z, azimuths, want in (
            ('open sea, waves from W and S', flat, (270, 180),
             'offshore/offshore/offshore/offshore'),
            ('land in the W, waves from E', land, (90,),
             'side/offshore/side/side'),
            ('land in the W, waves from SE', land, (135,),
             'side/offshore/side/side'),
            ('land in the W, waves from SSE', land, (160,),
             'side/offshore/side/side'),
            ('land in the W, waves along the coast from S', land, (180,),
             'side/offshore/side/side'),
            ('land in the NW corner, waves from SE', 8.0 - x - (11 - y),
             (135,), 'side/offshore/offshore/side')):
        got = rules(z, *azimuths)
        check(got == want, f'{name}: {got} (W/E/S/N; limit the same)')
    # Heights at an edge that the coast crosses are those one row inside
    # though the waves face it as much as the offshore edge
    z = np.repeat((3.0 - 0.8 * np.arange(40.0))[:, None], 20, 1)
    for a in (135, 150):
        h = F.wave_front_source(z, 100.0, 0.0, a, 2.0, 8.0)['height']
        below(np.abs(h[:, 0] - h[:, 5]).max(), 0.02 if a > 135 else 1e-9,
              f'straight coast, waves from {a}: height at the south edge '
              'against five rows inside (m)')
    # Volumes and the log
    top, s = bed(flat, [1.0], 40.0)
    g = [group([[270, 0.6, 8.0]], 0.5, 0.1), group([[180, 0.6, 8.0]], 0.5,
                                                   0.1)]
    r = move(top, s, 100.0, 0.5, g, [0.25])
    t = top.astype(float)
    out = ', '.join(f'{v:.3g}' for v in np.asarray(r['edges']).sum(axis=1))
    below(abs((t - flat).sum() + through(r, 100.0).sum()) / r['moved'],
          limit(1e-11, 1e-6), 'flat sea floor with two sources, 0.5 ka: '
          f'volume with what crossed the four edges ({out} m3 out, W/E/S/N), '
          'over the volume moved')
    check(r['wide'] == [24] * 4 and r['cut'] == [0, 1, 2, 3],
          f'its strips are as long as they may be ({r["wide"]} cells) and '
          'the waves still move their ends: told')
    r = move(*bed(flat, [1.0], 40.0), 100.0, 0.1, g, [0.25], edges=PINNED)
    check(0 in r['shallow'], 'pinned by its key on the flat sea floor: '
          'told that it is shallow')
    with tempfile.TemporaryDirectory() as d:
        path = run_file(d, WAVE)
        p = subprocess.run([sys.executable, '-m', 'sedarch', path], cwd=ROOT,
                           capture_output=True, text=True)
        log = p.stdout + p.stderr
        said = [x for x in log.split('\n') if 'grid edges for the sediment'
                in x]
        steps = [x for x in log.split('\n') if 'out over the grid edges (m3'
                 in x]
        check(p.returncode == 0 and len(said) == 1 and len(steps) > 0 and
              all(w in steps[0] for w in ('(offshore', '(side)')),
              'a run: the log gives the rules '
              f'({said[0].split(": ", 1)[-1] if said else "none"}) and the '
              f'volumes of {len(steps)} calls')


# 25 -------------------------------------------------------------------------

def uneven(dry=False, n=36):
    """Uneven sea floor with the land in the west; dry: the ends of the
    offshore edge too"""
    rng = np.random.default_rng(3)
    x, y = np.meshgrid(np.arange(n) / 0.6, np.arange(n) / 0.6, indexing='ij')
    z = 2 - 0.35 * x
    for _ in range(8):
        a, b = rng.uniform(0, 60, 2)
        z += rng.uniform(-4, 3) * np.exp(-((x - a) ** 2 + (y - b) ** 2) /
                                         rng.uniform(3, 8) ** 2)
    if dry:
        z[n - 4:, :4] = z[n - 4:, n - 4:] = 3.0
    return z


def mirrored():
    """The waves and the movement on an uneven bed do not depend on how the
    grid lies: mirrored north to south and turned by 90 degrees"""
    turn, back = (lambda a: a[:, ::-1].T), (lambda a: a.T[:, ::-1])
    for dry in (False, True):
        z = uneven(dry)
        for a in (90, 100, 80, 120, 60, 135, 45):
            one = F.wave_front_source(z, 100.0, 0.0, a, 2.0, 8.0)
            two = F.wave_front_source(z[:, ::-1], 100.0, 0.0, 180 - a, 2.0,
                                      8.0)
            three = F.wave_front_source(turn(z), 100.0, 0.0, a - 90, 2.0,
                                        8.0)
            wet = (z < 0) & np.isfinite(one['time'])
            m = {k: two[k][:, ::-1] for k in ('height', 'time', 'sx', 'sy')}
            t = {k: back(three[k]) for k in ('height', 'time', 'sx', 'sy')}
            height = max(np.abs(one['height'] - q['height']).max()
                         for q in (m, t))
            time = max(np.abs(one['time'][wet] - q['time'][wet]).max()
                       for q in (m, t))
            way = max(np.abs(one[k] - v)[wet].max() for k, v in (
                ('sx', m['sx']), ('sy', -m['sy']), ('sx', t['sy']),
                ('sy', -t['sx'])))
            below(max(height, time, way), 1e-9, f'waves from {a}, ends of '
                  f'the edge {"dry" if dry else "wet"}: height (m), time '
                  '(s) and direction, mirrored and turned')
    # Snell's law with the one celerity outside, that of the deepest node of
    # both edges: over a node with the celerity c, c cos / c_ref of the flux
    # comes in, cos from the direction given
    z = uneven()
    z[-1, 9:] -= 9.0  # Deepest away from the corner that both edges share
    c = np.where(z < 0, np.sqrt(9.81 * np.maximum(-z, 0.0)), 0.0)
    rows = F._seeds(z < 0, 100.0, -math.cos(math.radians(30)),
                    math.sin(math.radians(30)), c, (True,) * 4)[2]
    cref = max(c[-1].max(), c[:, 0].max())
    worst = max(abs(q[4] - c[q[0], q[1]] / cref * (
        math.cos(math.radians(30)) if q[2] else 0.5)) for q in rows)
    check(c[-1].max() > 1.1 * c[:, 0].max() and
          {q[2:4] for q in rows} == {(-1, 0), (0, 1)} and worst < 1e-12,
          f'one celerity outside for both edges, share off by {worst:.0e}')
    old = sharp(1e-7)
    z = uneven().astype(REAL).astype(float)
    for a in (90, 100, 120, 135):
        beds, outs = [], []
        for grid, azimuth, undo, order in (
                (z, a, lambda q: q, (0, 1, 2, 3)),
                (z[:, ::-1], 180 - a, lambda q: q[:, ::-1], (0, 1, 3, 2)),
                (turn(z), a - 90, back, (2, 3, 1, 0))):
            top, s = bed(grid, [0.4, 0.6], 20.0)
            r = move(top, s, 100.0, 0.02, [group([[azimuth, 1.0, 8.0]], 1,
                                                 0.05)], [0.25, 0.02])
            beds.append(undo(top.astype(float)))
            outs.append(np.asarray(r['edges']).sum(1)[list(order)])
        moved = np.abs(beds[0] - z).max()
        off = max(np.abs(b - beds[0]).max() for b in beds[1:])
        out = max(np.abs(o - outs[0]).max() for o in outs[1:]) / 100.0 ** 2
        check(moved > 0.05 and np.abs(outs[0]).max() > 0 and
              off < limit(1e-5, 1e-3) and out < limit(1e-4, 0.02),
              f'waves from {a}, 0.02 ka: the bed moves by up to '
              f'{moved:.2f} m and differs by {off:.1e} m (limit '
              f'{limit(1e-5, 1e-3):g}), the volumes over the edges by '
              f'{out:.1e} m over one cell (limit {limit(1e-4, 0.02):g})')
    W.SETTLED = old


# 26 -------------------------------------------------------------------------

def strip_between_calls():
    """The cells outside an edge keep their bed and layers from one call to
    the next, and what is laid on an edge cell meanwhile is laid on them"""
    from sedarch.processes.wave_strip import Outside
    x = np.arange(6.0)
    top, s = bed(np.repeat((-2.0 - x)[:, None], 4, 1), [0.4, 0.6], 5.0)
    o = Outside(top.shape)
    h, t = o.begin(top, s)
    h, t = o.widen(h, t, 0.0, 1, 3)
    load = t.new_load()
    load[6:] = [0.75, 0.0]  # Outside only, and of another composition
    t.lay(load)
    h[6:] += 0.75
    was, lay = h.copy(), t.as_map(t.layers).astype(float)
    o.end(h, t, top, s)
    h, t = o.begin(top, s)
    below(max(np.abs(h - was).max(), np.abs(t.as_map(t.layers) - lay).max()),
          1e-12, 'bed and layers outside the edge from call to call (m)')
    load = s.new_load()
    load[5] = [0.0, 0.25]
    s.lay(load)
    top[5] += 0.25
    h, t = o.begin(top, s)
    want = lay.sum(axis=2)
    want[5:] += [0.0, 0.25]
    below(max(np.abs(h[5:] - was[5:] - 0.25).max(), np.abs(
        t.as_map(t.layers).sum(axis=2) - want).max()), limit(1e-12, 1e-6),
        'and with what was laid on the edge cells meanwhile (m)')


def long_grid():
    """The offshore edge against the same shore on a grid four times as long,
    where no rule of an edge acts"""
    strip_between_calls()

    # Length and height of the land (m), slope, cells of the grid and of a
    # side (m), amplitude and period, sed_factor, time (ka)
    for land, high, slope, n, dx, a, p, factor, time in (
            (6000, 25, 0.004, 160, 100.0, 1.0, 8.0, 0.05, 60.0),
            (1500, 10, 0.01, 30, 100.0, 0.4, 10.0, 0.1, 40.0),
            (3000, 10, 0.002, 70, 100.0, 1.5, 7.0, 0.02, 20.0),
            (1000, 15, 0.02, 60, 50.0, 1.5, 9.0, 0.05, 30.0)):
        def run(edge, calls, cells):
            x = np.arange(cells) * dx
            z = np.where(x < land, high * (1 - x / land), -(x - land) * slope)
            top, s = bed(np.repeat(z[:, None], 3, 1), [0.4, 0.6], 200.0)
            first = top.astype(float)
            r = move(top, s, dx, time, [group([[90, a, p]], 1, factor)],
                     [0.25, 0.02], calls, edges=('closed', edge, 'closed',
                                                 'closed'))
            change = (top - first)[:n]
            r['left'] = change.sum() + np.asarray(
                r['edges'])[1].sum() / dx ** 2
            return change[:, 1], r

        want, _ = run('closed', 12, 4 * n)
        deep = ((n - 1) * dx - land) * slope
        print(f'         slope {slope:g} to {deep:.0f} m, waves of {a:g} m '
              f'and {p:g} s, {time:g} ka: mean change of '
              f'the inner {n} cells on {4 * n} cells {want.mean():.3f} m')
        for edge, calls in (('closed', 12), ('pinned', 12), ('ghost', 12),
                            ('open', 1), ('open', 12), ('open', 60)):
            got, r = run(edge, calls, n)
            rms = np.sqrt(((got - want) ** 2).mean())
            text = f'{edge}, {calls} call(s): mean {got.mean():.3f} m, rms ' \
                f'difference {rms:.3f} m'
            if edge != 'open':
                print('         ' + text)
                continue
            error = abs(got.mean() / want.mean() - 1)
            check(error < 0.1 and rms < 0.1 * np.sqrt((want ** 2).mean()) and
                  r['wide'][1] > 0, f'{text}, strip of {r["wide"][1]} cells: '
                  f'mean {100 * error:.1f} % off (limit 10 %), rms below 10 % '
                  'of that of the change')
            below(abs(r['left']) / r['moved'], limit(1e-11, 1e-6),
                  'volume with what left over the edge, over the volume moved')


# 27 -------------------------------------------------------------------------

def oblique():
    """Side edges that an uneven coast crosses at an angle, under oblique
    waves, against the same coast on a grid that goes on for 8 km to both
    sides"""
    dx = 200.0

    def run(more, azimuth, side):
        x = (np.arange(50) + 0.5) * dx
        y = (np.arange(40 + 2 * more) - more + 0.5) * dx
        x, y = np.meshgrid(x, y, indexing='ij')
        z = 5 - 0.004 * x - 1.5 * np.cos(y / 8000 * 3 * np.pi + 1.2) * \
            np.exp(-((x - 2500) / 2500) ** 2)
        top, s = bed(z, [0.4, 0.6], 100.0)
        first = top.astype(float)
        r = move(top, s, dx, 1.0, [group([[azimuth, 1.0, 8.0]], 1, 0.05)],
                 [0.25, 0.02], edges=('closed', 'open', side, side))
        return (top - first)[:, more:more + 40], \
            np.asarray(r['edges']).sum(1), r

    def rms(a):
        return np.sqrt((a ** 2).mean())

    for azimuth in (135, 60):
        want, out, _ = run(40, azimuth, 'open')
        got = {k: run(0, azimuth, k) for k in ('open', 'offshore', 'pinned',
                                               'ghost', 'closed')}
        off = {k: rms(v[0] - want) for k, v in got.items()}
        text = ', '.join(f'{k} {off[k]:.2f} m (mean {v[0].mean():.2f} m)'
                         for k, v in got.items())
        check(off['open'] < 0.25 * rms(want) and
              off['open'] < min(off['ghost'], off['closed']) and
              got['open'][2]['rules'][2:] == ('side', 'side'),
              f'waves from {azimuth}, 1 ka, change on the wide grid rms '
              f'{rms(want):.2f} m, mean {want.mean():.2f} m; difference from '
              f'it: {text} (limit for open 25 % of the change, and less than '
              'ghost and closed)')
        south, north = got['open'][1][2:]
        print(f'         out over the south and north edge {south:.3g} and '
              f'{north:.3g} m3; on the wide grid {out[2]:.3g} and '
              f'{out[3]:.3g}')


# 28 -------------------------------------------------------------------------

def bulge():
    """The sides of a coast with a bulge like a delta in the middle, and of
    one that sinks there, waves straight in, against a grid five times as
    wide. The offshore edge is too deep for the waves to move the bed, so
    what crosses the lines of the sides follows from the change beyond"""
    dx, ny = 100.0, 40

    def run(edge, wide, slope, a, p, factor, time, high, rx, ry, sink, calls,
            level=False):
        n = wide * ny
        x = np.arange(int(56 / slope / dx)) * dx - 6 / slope
        y = (np.arange(n) - (n - 1) / 2) * dx
        x, y = np.meshgrid(x, y, indexing='ij')
        shape = np.exp(-((x - 500) / rx) ** 2 - (y / ry) ** 2)
        m = (n - ny) // 2
        if level:  # Beyond the sides all is as at the sides
            shape[:, :m] = shape[:, m:m + 1]
            shape[:, m + ny:] = shape[:, m + ny - 1:m + ny]
        top, s = bed(-slope * x + high * shape, [0.5, 0.5], 100.0)
        first = top.astype(float)
        out, step, outside = np.zeros(4), None, None
        for _ in range(calls):
            top -= (sink / calls * shape).astype(top.dtype)
            r = W.move_by_waves(
                top, s, dx, time / calls, 0.0, lambda h: F.wave_sources(
                    h, dx, 0.0, 0.0, [group([[90, a, p]], 1.0, factor)],
                    settings()), [0.25, 0.05], 0.1, first_step=step,
                outside=outside, edges=('closed', 'open', edge, edge))
            step, outside = r['step'], r['outside']
            out += np.asarray(r['edges']).sum(axis=1)
        change = top - first + sink * shape
        out[2] += change[:, :m].sum() * dx ** 2
        out[3] += change[:, m + ny:].sum() * dx ** 2
        return change[:, m:m + ny], out / 1e6, outside

    for name, case in (
            ('bulge, slope 0.006, waves of 1 m',
             (0.006, 1.0, 6.0, 0.03, 20.0, 8.0, 1500.0, 1000.0, 0.0, 4)),
            ('bulge, slope 0.012, waves of 0.6 m',
             (0.012, 0.6, 8.0, 0.1, 20.0, 10.0, 1000.0, 800.0, 0.0, 4)),
            ('a bulge that the sides cut, 7 % of its height there',
             (0.012, 0.6, 8.0, 0.1, 20.0, 10.0, 1000.0, 1200.0, 0.0, 4)),
            ('sinking by 24 m in the middle in 80 ka, narrow',
             (0.006, 1.0, 6.0, 0.03, 80.0, 0.0, 1200.0, 800.0, 24.0, 40)),
            ('the same, wider',
             (0.006, 1.0, 6.0, 0.03, 80.0, 0.0, 1200.0, 1000.0, 24.0, 40)),
            ('the same, a basin that the sides cut, 6 % of its depth there',
             (0.006, 1.0, 6.0, 0.03, 80.0, 0.0, 1200.0, 1200.0, 24.0, 40))):
        want, there, _ = run('closed', 5, *case)
        print(f'         {name}: on the wide grid mean change '
              f'{want.mean():.3f} m, out over the south and north line '
              f'{there[2]:.2f} and {there[3]:.2f}e6 m3')
        cut = 'cut' in name
        for edge in ('open', 'pinned', 'ghost'):
            got, out, outside = run(edge, 1, *case)
            error = got.mean() / want.mean() - 1
            text = f'{edge}: mean change {got.mean():.3f} m, {error:+.1%}, ' \
                f'out {out[2]:.2f} and {out[3]:.2f}e6 m3'
            if edge != 'open' or cut:
                print('         ' + text)
            if edge != 'open':
                continue
            if cut:
                # The grid knows nothing of what is beyond its sides: held to
                # the wide grid that is there as the strips take it to be
                want, there, _ = run('closed', 5, *case, level=True)
                error = got.mean() / want.mean() - 1
                text = 'open, against a wide grid that goes on level: mean ' \
                    f'{want.mean():.3f} m, {error:+.1%}'
            check(abs(error) < 0.1 and np.abs(out[:2]).max() < 1e-3 *
                  np.abs(out[2:]).max(), f'{text} (limit 10 %), strips of '
                  f'{outside.wide[2]} and {outside.wide[3]} cells')


# 29 -------------------------------------------------------------------------

def lee():
    """An offshore edge that the waves leave by, behind a bank"""
    def run(cells, edge):
        x = np.arange(cells) * 100.0
        z = np.where(x < 4000, -60 + 0.013 * x, -8 - 0.001 * (x - 4000))
        top, s = bed(np.repeat(z[:, None], 3, 1), [0.4, 0.6], 200.0)
        first = top.astype(float)
        move(top, s, 100.0, 10.0, [group([[270, 1.0, 8.0]], 1, 0.05)],
             [0.25, 0.02], edges=('open', edge, 'closed', 'closed'))
        return (top - first)[:100, 1]

    want = run(400, 'closed')
    off = {k: np.sqrt(((run(100, k) - want) ** 2).mean())
           for k in ('open', 'pinned', 'ghost', 'closed')}
    check(off['open'] < 0.1 * np.sqrt((want ** 2).mean()) and
          off['open'] == min(off.values()), 'waves leaving, 10 ka: mean '
          f'change on 400 cells {want.mean():.2f} m; rms difference on 100 '
          'cells: ' + ', '.join(f'{k} {v:.3f} m' for k, v in off.items()) +
          ' (limit for open 10 % of the change, and the least)')


TESTS = [('Plane beach', plane_beach),
         ('Breaking on three slopes', slopes),
         ('Measured wave heights', measured_waves),
         ('Laws of breaking and friction', breaking_laws),
         ('Laws of the sediment movement', rates),
         ('Shoreface of 1000 years', response_depth),
         ('Deepest movement', deepest_movement),
         ('Against other solutions', against_others),
         ('Coast', coast),
         ('Maps with islands, sorting', maps),
         ('factor and sed_factor', factors),
         ('Turned grid, order of sizes, copies', turned),
         ('Dry, deep, narrow and closed grids', odd_grids),
         ('When the waves are computed again', updates),
         ('With the onshore drift', with_drift),
         ('With and without numba', with_and_without_numba),
         ('Keys of the run file', keys),
         ('Whole runs', whole_runs),
         ('Rivers after waves', rivers_after_waves),
         ('Open and closed grid edges', grid_edges),
         ('Shares of the time', time_shares),
         ('Rules at the shore', shore_rules),
         ('Limits of the solver', limits),
         ('Rules of the grid edges', edge_rules),
         ('Mirrored and turned grids', mirrored),
         ('Offshore edge against a long grid', long_grid),
         ('Side edges against a wide grid', oblique),
         ('Sides of a coast with a bulge against a wide grid', bulge),
         ('Edge the waves leave by against a long grid', lee)]


def main():
    p = argparse.ArgumentParser(description='Benchmarks of the waves and '
                                'the sediment they move')
    p.add_argument('--no-numba', action='store_true')
    p.add_argument('--only', default='')
    p.add_argument('--scenario', help=argparse.SUPPRESS)
    a = p.parse_args()
    if a.scenario:
        np.savez(a.scenario, **scenario())
        return 0
    print(f'{32 if SINGLE else 64} bit, '
          f'{"with" if HAVE_NUMBA else "without"} numba')
    only = [int(x) for x in a.only.split(',') if x]
    for k, (name, fn) in enumerate(TESTS, 1):
        if only and k not in only:
            continue
        print(f'{k}. {name}')
        fn()
    print(f'\n{failures} failure(s)' if failures else '\nAll passed')
    return 1 if failures else 0


if __name__ == '__main__':
    sys.exit(main())
