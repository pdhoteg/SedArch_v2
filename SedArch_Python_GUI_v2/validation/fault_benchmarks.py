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
"""Benchmarks of the faults (processes/faults.py).

  python3 validation/fault_benchmarks.py [--only N,N]

1. The ground moves the same however the trace is drawn: extra points near
   the bends, every 1 km, every 200 m, strands 2 to 50 km past the grid; all
   profiles, strike-slip, normal and reverse; also at depth (fold_layers).
2. The same on cells of 50, 100 and 200 m.
3. The drop at the middle of a slanted piece by hand; a bend drawn as an arc
   of 50 m radius against one drawn as a corner.
4. Dextral and sinistral mirror each other; a restraining bend rises as much
   as a releasing bend sinks.
5. Two traces that link, the second drawn with more points.
6. Sideways motion past a releasing and a restraining bend: a pile of three
   sediments keeps each of them, in steps of 2 and 10 ka, on cells of 50, 100
   and 200 m, with rigid, fading and elastic motion; none below 0.
7. Across the edges: what is on the grid changes by what came in less what
   went out.
8. Straight strike-slip fault: every column whole, none shared or joined.
9. Runs: the thickness in the result is that of the layers, and the log
   tests the balance of the lateral motion.
"""

from __future__ import annotations

import argparse
import io
import math
import os
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from sedarch.config import FaultGroup  # noqa: E402
from sedarch.core.strata import Strata  # noqa: E402
from sedarch.numerics import COMPLEX, REAL  # noqa: E402
from sedarch.processes import faults as F  # noqa: E402

failures = 0
STEP = [(-2000, 7000), (6000, 7000), (9000, 3000), (18000, 3000)]
CLOSE = [(x, 10000 - y) for x, y in STEP]  # the step to the other side
GENTLE = [(3000, -2000), (5000, 2500), (5600, 6000), (5000, 12000)]


def check(text, ok):
    global failures
    if not ok:
        failures += 1
    print(f'   {"ok  " if ok else "FAIL"} {text}')


def group(trace, kind, **k):
    d = dict(factor=REAL(1), type=kind, trace=points(trace), taper=F.NONE,
             hw_decay=REAL(1500), fw_decay=REAL(1500))
    if kind in (F.DEXTRAL, F.SINISTRAL):
        d.update(strike=REAL(90), dip=REAL(70))
    else:  # the same slip however far the trace runs
        d.update(strike=REAL(8))
    d.update(k)
    return FaultGroup(**d)


def points(trace):
    return np.array([complex(*p) for p in trace], COMPLEX)


def faults(groups, nx=160, ny=100, cs=100):
    fs = F.FaultSet()
    log = io.StringIO()
    if not fs.build(groups, nx, ny, cs, log):
        raise ValueError(log.getvalue())
    return fs


def cut(trace, step):
    out = [trace[0]]
    for a, b in zip(trace, trace[1:]):
        n = max(1, round(math.dist(a, b) / step))
        out += [(a[0] + (b[0] - a[0]) * i / n, a[1] + (b[1] - a[1]) * i / n)
                for i in range(1, n + 1)]
    return out


def near_bends(trace, d=100):
    out = [trace[0]]
    for i in range(1, len(trace) - 1):
        for o, s in ((i - 1, 0), (i + 1, 1)):
            n = math.dist(trace[i], trace[o])
            p = tuple(trace[i][k] + (trace[o][k] - trace[i][k]) * d / n
                      for k in (0, 1))
            out += [trace[i], p] if s else [p]
    return out + [trace[-1]]


def drawn():
    kinds = {'dextral': (STEP, F.DEXTRAL, {}),
             'normal, gently bent': (GENTLE, F.NORMAL, {}),
             'reverse, gently bent': (GENTLE, F.REVERSE, {}),
             'normal, elliptical taper': (GENTLE, F.NORMAL, {'taper': 1}),
             'inclined shear': (GENTLE, F.NORMAL, {'profile': 2}),
             'trishear': (GENTLE, F.REVERSE,
                          {'profile': 3, 'tip_depth': REAL(1000)}),
             'elastic': (STEP, F.DEXTRAL, {'profile': 4}),
             'fault bend': (GENTLE, F.REVERSE,
                            {'profile': 5, 'dip': REAL(30),
                             'detachment_depth': REAL(2000)}),
             'detachment fold': (GENTLE, F.REVERSE, {'profile': 6})}
    for name, (tr, kind, k) in kinds.items():
        def field(t, depth=0):
            fs = faults([group(t, kind, **k)])
            if depth:
                fs.set_depth_step(depth)
                return fs._build_depth(0, 1)
            return fs.faults[0].response
        a = field(tr)
        ways = {'near the bends': near_bends(tr), '1 km': cut(tr, 1000),
                '200 m': cut(tr, 200)}
        if k.get('taper') is None:
            for km in (10, 50):
                s = [np.subtract(tr[0], tr[1]), np.subtract(tr[-1], tr[-2])]
                e = [v / np.hypot(*v) * km * 1000 for v in s]
                ways[f'{km} km longer'] = [tuple(tr[0] + e[0])] + tr + \
                    [tuple(tr[-1] + e[1])]
        worst = {n: float(np.abs(field(w) - a).max() / np.abs(a).max())
                 for n, w in ways.items() if name != 'elastic' or
                 'longer' not in n}
        n = max(worst, key=worst.get)
        check(f'{name}: largest change at any node {worst[n]:.1e} of the '
              f'largest motion ({n})', worst[n] < 1e-6)
        if k.get('profile') in (2, 3, 5):
            a = field(tr, 800)
            w = max(float(np.abs(field(ways[n], 800) - a).max())
                    for n in ('near the bends', '200 m'))
            check(f'{name}, 800 m down: {w / np.abs(a).max():.1e}',
                  w < 1e-6 * np.abs(a).max())


def cells():
    for name, tr, kind in (('dextral', STEP, F.DEXTRAL),
                           ('normal', GENTLE, F.NORMAL)):
        v = []
        for cs in (50, 100, 200):
            r = faults([group(tr, kind)], 16000 // cs, 10000 // cs,
                       cs).faults[0].response
            v.append(float(r.sum()) * cs * cs * 100 / 1e9)
        check(f'{name}: 100 m of slip, volume on 50, 100, 200 m cells ' +
              ', '.join(f'{x:.3f}' for x in v) + ' km3',
              max(v) - min(v) < 0.015 * abs(v[0]))


def by_hand():
    r = faults([group(STEP, F.DEXTRAL)]).faults[0].response
    want = -math.sin(math.atan2(4, 3)) * math.tan(math.radians(70)) / 2
    check(f'middle of the slanted piece: {r[75, 50]:.6f} m per m of slip, by '
          f'hand {want:.6f}', abs(r[75, 50] - want) < 1e-9)
    # a corner of 53 degrees rounded off with an arc of radius R
    arc = [STEP[0]]
    turn = math.atan2(4, 3)
    rad = 50.
    for (x, y), s in ((STEP[1], 1), (STEP[2], -1)):
        t = rad * math.tan(turn / 2)
        c = (x - t, y - rad) if s > 0 else (x + t, y + rad)
        a = [turn * i / 20 for i in range(21)]
        p = [(c[0] + rad * math.sin(q), c[1] + s * rad * math.cos(q))
             for q in a]
        arc += p if s > 0 else [(c[0] - rad * math.sin(q),
                                 c[1] - rad * math.cos(q))
                                for q in reversed(a)]
    arc.append(STEP[3])
    b = faults([group(arc, F.DEXTRAL)]).faults[0].response
    check(f'corner {r.sum() / 1e3:.4f}, arc {b.sum() / 1e3:.4f} (sum, 1000 m)'
          f'; typical difference {np.median(np.abs(r - b)):.1e}',
          abs(b.sum() / r.sum() - 1) < 0.02)


def mirror():
    flip = [(x, 9900 - y) for x, y in STEP]
    a = faults([group(STEP, F.DEXTRAL)]).faults[0].response
    b = faults([group(flip, F.SINISTRAL)]).faults[0].response
    c = faults([group(STEP, F.SINISTRAL)]).faults[0].response
    check(f'mirrored {np.abs(a - b[:, ::-1]).max():.1e}, other sense '
          f'{np.abs(a + c).max():.1e}',
          max(np.abs(a - b[:, ::-1]).max(), np.abs(a + c).max()) < 1e-9)


def linked():
    one = [(3000, -2000), (3000, 5500)]
    two = [(5000, 4500), (5000, 12000)]
    r = []
    for t in (two, cut(two, 300)):
        g = group(one, F.NORMAL, taper=1, link_to=REAL(2))
        fs = faults([g, group(t, F.NORMAL, taper=1)])
        z = np.zeros((160, 100), REAL)
        fs.add_displacement(z, 0, 1, io.StringIO())
        r.append(z)
    check(f'largest change {np.abs(r[0] - r[1]).max():.1e} m of '
          f'{np.abs(r[0]).max():.2f}', np.abs(r[0] - r[1]).max() < 1e-6)


def pile(nx, ny, cs, x, y):
    """Layers of three sediments, 10 m, 400 m wide: 5.03 million m3"""
    s = Strata(nx, ny, [1, 0, 0])
    X, Y = np.meshgrid(np.arange(nx) * cs, np.arange(ny) * cs, indexing='ij')
    h = 10 * np.exp(-((X - x) ** 2 + (Y - y) ** 2) / 400 ** 2)
    for f in ((.7, .2, .1), (.1, .3, .6)):
        s.open_layer()
        s.lay((h[:, :, None] / 2 * np.array(f)).astype(REAL))
    return s


def move(trace, kind, x, y, cs=100, dt=2, **k):
    nx, ny = 16000 // cs, 10000 // cs
    fs = faults([group(trace, kind, factor=REAL(10), lateral=True, **k)], nx,
                ny, cs)
    s = pile(nx, ny, cs, x, y)
    a = s.inventory()
    net = np.zeros(3)
    joined = 0
    z = np.zeros((nx, ny), REAL)
    for i in range(round(100 / dt)):
        fs.add_displacement(z, i * dt, (i + 1) * dt, io.StringIO())
        moved, src = fs.lateral_sources()
        if moved:
            per = s.layers.sum(axis=1)
            net += per[src[fs.split.enters]].sum(0) - \
                (per * fs.split.moving[:, None])[fs.split.leaves].sum(0)
            joined += int((fs.split.joins >= 0).sum())
            s.rearrange(src, fs.split)
    return s, a, s.inventory(), net, joined


def piles():
    for name, tr, kind, x, y in (
            ('releasing bend', STEP, F.DEXTRAL, 7500, 5000),
            ('its corner', STEP, F.DEXTRAL, 6000, 7000),
            ('restraining bend', STEP, F.SINISTRAL, 7500, 5000),
            ('its corner', STEP, F.SINISTRAL, 9000, 3000),
            ('north block', STEP, F.DEXTRAL, 8000, 8500),
            ('across the straight part', STEP, F.DEXTRAL, 3000, 7000)):
        worst = 0.
        low = 0.
        for k in ({}, {'dt': 10}, {'cs': 50}, {'cs': 200},
                  {'lateral_decay': REAL(1500)}, {'profile': 4}):
            s, a, b, net, _ = move(tr, kind, x, y, **k)
            worst = max(worst, float(np.abs((b - net) / a - 1).max()))
            low = min(low, float(s.layers.min()))
            if not k:
                v = b.sum() * 1e4 / 1e6
        check(f'{name}: {v:.2f} million m3; largest change of a sediment '
              f'{worst:.1e}', worst < 1e-9 and low >= 0)
    s, *_ = move(STEP, F.DEXTRAL, 7500, 5000)
    check(f'thickest place after the opening {s.thickness().max():.2f} m '
          '(10 m before)', s.thickness().max() <= 10 + 1e-9)


def edges():
    for name, x, y in (('west, block moves out', 300, 1500),
                       ('east, block moves out', 15700, 8500),
                       ('west, block moves in', 0, 8500)):
        _, a, b, net, _ = move(STEP, F.DEXTRAL, x, y)
        check(f'{name}: {a.sum() / 100:.2f} -> {b.sum() / 100:.2f} million '
              f'm3, over the edges {net.sum() / 100:+.2f}',
              np.abs(b - a - net).max() < 1e-9 * a.sum())


def straight():
    s, a, b, _, joined = move([(-2000, 5000), (18000, 5000)], F.DEXTRAL, 8000,
                              5000)
    check(f'columns joined {joined}, change {np.abs(b / a - 1).max():.1e}',
          joined == 0 and np.abs(b - a).max() < 1e-9)


def along(az, cs=100, slip=3000, dt=2, kind=F.SINISTRAL, pieces=1,
          turn=0):
    """Even mud and a thick patch beside a straight line at az degrees from
    north, moved along it: (the mud after it, the patch: volume before, after
    and over the edges (m3), way made by its middle along the line and off
    it, its spread before and after (m))"""
    nx, ny = int(14000 / cs) + 1, int(11000 / cs) + 1
    u = np.array([math.sin(math.radians(az)), math.cos(math.radians(az))])
    c = np.array([7037., 5519.])
    trace = [tuple(c + a * u) for a in np.linspace(-5e4, 5e4, pieces + 1)]
    fs = faults([group(trace, kind, factor=REAL(slip / 100), lateral=True,
                       taper=3, strike=REAL(az + turn))], nx, ny, cs)
    X, Y = np.meshgrid(np.arange(nx) * cs, np.arange(ny) * cs, indexing='ij')
    off = (X - c[0]) * u[1] - (Y - c[1]) * u[0]
    way = (X - c[0]) * u[0] + (Y - c[1]) * u[1]
    s = Strata(nx, ny, [1, 0, 0])
    s.open_layer()
    s.lay(np.full((nx, ny, 3), [60, 40, 0], REAL))
    s.open_layer()
    h = 50 * np.exp(-((off - 400) ** 2 + way ** 2) / 300 ** 2) * (off > 0)
    s.lay((h[:, :, None] * np.array([0, 0, 1])).astype(REAL))
    a = s.inventory()
    net = np.zeros(3)
    z = np.zeros((nx, ny), REAL)
    for i in range(round(100 / dt)):
        fs.add_displacement(z, i * dt, (i + 1) * dt, io.StringIO())
        moved, src = fs.lateral_sources()
        if moved:
            per = s.layers.sum(axis=1)
            net += per[src[fs.split.enters]].sum(0) - \
                (per * fs.split.moving[:, None])[fs.split.leaves].sum(0)
            s.rearrange(src, fs.split)
    g = s.layer_map(1)

    def middle(w):
        a_, o = (w * way).sum() / w.sum(), (w * off).sum() / w.sum()
        return a_, o, math.sqrt((w * ((way - a_) ** 2 + (off - o) ** 2)).sum()
                                / w.sum())
    m0, m1 = middle(h), middle(g)
    return s.layer_map(0), np.abs(s.inventory() - a - net).max() / a.max(), \
        (h.sum() * cs * cs, g.sum() * cs * cs), \
        (m1[0] - m0[0], m1[1] - m0[1]), (m0[2], m1[2])


def oblique():
    """Motion along a line neither opens nor closes the ground"""
    for name, cases in (
            ('N0E to N172.5E, each 7.5 degrees, N60.8E, N63E',
             [(a, {}) for a in [*np.arange(0, 180, 7.5), 60.8, 63]]),
            ('cells of 50 and 200 m', [(a, {'cs': c}) for a in (30, 60.8, 75)
                                       for c in (50, 200)]),
            ('slip of 300 m and 1 km', [(a, {'slip': v}) for a in (30, 60.8)
                                        for v in (300, 1000)]),
            ('10 and 600 m a step', [(a, {'dt': d}) for a in (30, 60.8)
                                     for d in (1 / 3, 20)]),
            ('dextral', [(a, {'kind': F.DEXTRAL}) for a in (30, 60.8, 120)]),
            ('a line of 7 pieces', [(a, {'pieces': 7}) for a in (30, 60.8)])):
        low, high, off, vol, way, side = 1e9, 0, 0, 0, 0, 0
        for az, k in cases:
            mud, rest, (v0, v1), w, _ = along(az, **k)
            low, high = min(low, mud.min()), max(high, mud.max())
            off = max(off, rest)
            vol = max(vol, abs(v1 / v0 - 1))
            # the sediment to the right of the line goes half of the slip
            goal = k.get('slip', 3000) / 2 * \
                (1 if k.get('kind', F.SINISTRAL) == F.SINISTRAL else -1)
            way = max(way, abs(w[0] - goal) / k.get('cs', 100))
            side = max(side, abs(w[1]) / k.get('cs', 100))
        check(f'{name}: 100 m of mud {low:.2f} to {high:.2f}; total to '
              f'{off:.0e}; a patch: volume to {vol:.0e}, place along the '
              f'line to {way:.2f} cells, across to {side:.2f}',
              low > 99.99 and high < 100.01 and off < 1e-9 and vol < 1e-9 and
              way < 1 and side < 1)


def strip():
    """Ground that opens or closes at an oblique line: 3 km of slip 5
    degrees off it, seen as means over 1 km of the line"""
    for name, turn in (('opening', 5), ('closing', -5)):
        for cs in (50, 100, 200):
            az = 60.8
            mud, rest, *_ = along(az, cs=cs, turn=turn)
            nx, ny = mud.shape
            X, Y = np.meshgrid(np.arange(nx) * cs, np.arange(ny) * cs,
                               indexing='ij')
            u = (math.sin(math.radians(az)), math.cos(math.radians(az)))
            # rows of cells counted from the line, one value each
            first = np.ceil((5519 + (X[:, 0] - 7037) * u[1] / u[0]) / cs)
            row = np.arange(ny)[None, :] - first[:, None]
            w = (X > 3000) & (X < 11000)
            uneven, wide = 0, 0
            for k in range(-12, 12):
                v = mud[w & (row == k)]
                if v.size:
                    uneven = max(uneven, np.ptp(v))
                    wide += abs(v.mean() - 100) > 1
            check(f'{name}, cells of {cs} m: along each row even to '
                  f'{uneven:.1f} m, changed strip {wide * cs * u[0]:.0f} m '
                  f'wide, {mud.min():.0f} to {mud.max():.0f} m; total to '
                  f'{rest:.0e}', uneven < 1 and rest < 1e-9)


def slide():
    """A pile pushed against an oblique line 500 m from the west or east:
    it stops there and goes on with the part of its motion along the line.
    (Motion not made yet: to half a cell each way; the steps of the line: to
    one cell)"""
    worst, vol = 0, 0
    for az in (20, 45, 60, 120, 135, 143):
        u = np.array([math.sin(math.radians(az)), math.cos(math.radians(az))])
        c = np.array([8000., 5000.])
        tr = [tuple(c - 3e4 * u), tuple(c + 3e4 * u)]
        for cs in (50, 100, 200):
            nx, ny = 16000 // cs, 10000 // cs
            fs = faults([group(tr, F.DEXTRAL if az < 90 else F.SINISTRAL,
                               factor=REAL(10), lateral=True, taper=3)], nx,
                        ny, cs)
            on = fs.faults[0].side == 1
            s = pile(nx, ny, cs, 8000, 5000)
            s.store[~on.T.ravel()] = 0
            X, Y = np.meshgrid(np.arange(nx) * cs, np.arange(ny) * cs,
                               indexing='ij')
            h = s.thickness()
            v = np.array([fs.faults[0].ux[on].mean(), 0]) * 1000
            off = np.abs((X - c[0]) * u[1] - (Y - c[1]) * u[0])
            part = np.minimum(1, off / abs(v[0] * u[1]))
            t = v @ u * u  # along the line; the rest until it stops
            goal = [(h * (A + t[i] + (v - t)[i] * part)).sum() / h.sum()
                    for i, A in enumerate((X, Y))]
            z = np.zeros((nx, ny), REAL)
            for i in range(50):
                fs.add_displacement(z, i * 2, i * 2 + 2, io.StringIO())
                moved, src = fs.lateral_sources()
                if moved:
                    s.rearrange(src, fs.split)
            g = s.thickness()
            vol = max(vol, abs(g.sum() / h.sum() - 1))
            worst = max(worst, math.hypot(
                (g * X).sum() / g.sum() - goal[0],
                (g * Y).sum() / g.sum() - goal[1]) / cs)
    check(f'18 cases: middle of the pile to {worst:.2f} cells from where it '
          f'should be, volume to {vol:.0e}', worst < 1.5 and vol < 1e-9)


RUN = '''output = "{d}/r.gridb"
[grid]
cellside = 100
nx = 160
ny = 100
[bathymetry]
file = "{d}/b.grid"
[sediments]
diameters = [0.2, 0.02]
base_fractions = [0.5, 0.5]
[time]
start = 0
step_duration = 5
step_count = 10
sealevel = 0
[pelagic]
rate = 0.05
composition = [0.3, 0.7]
min_depth = 1
full_depth = 2
{more}
[[fault]]
factor = 20
type = "{kind}"
dip = 70
strike = 90
hw_decay = 1500
fw_decay = 1500
taper = "none"
lateral = true
trace = {trace}
'''


def runs():
    from sedarch_check import Result
    for kind in ('dextral', 'sinistral'):
        with tempfile.TemporaryDirectory() as d:
            with open(d + '/b.grid', 'w') as f:
                f.write('NX = 160\nNY = 100\nCELLSIDE = 100\nBATHYMETRY =\n' +
                        (' '.join(['-1200'] * 160) + '\n') * 100)
            text = RUN.replace('nx = 160\nny = 100\n', '')
            with open(d + '/run.toml', 'w') as f:
                f.write(text.format(d=d, kind=kind, more='', trace=[
                    list(p) for p in STEP]))
            p = subprocess.run([sys.executable, '-m', 'sedarch',
                                d + '/run.toml'], cwd=ROOT, text=True,
                               capture_output=True)
            log = p.stdout + p.stderr
            line = [x for x in log.split('\n') if
                    x.strip().startswith('lateral motion') and 'tested' in x]
            if p.returncode or not line:
                check(f'{kind}: the run failed: {log[-300:]}', False)
                continue
            change, inn, out = (float(x) for x in line[0].split()[2:5])
            r = Result(d + '/r.gridb')
            t = r.thickness()
            rain = 0.05 * 50 * 160 * 100 * 1e4 / 1e9
            have = float(t.sum()) * 1e4 / 1e9
            check(f'{kind}: fill {have:.6f} km3, rain {rain:.6f}, over the '
                  f'edges {inn - out:+.6f}; layers {t.min():.2g} to '
                  f'{t.max():.3g} m', abs(have - rain - inn + out) < 3e-6 and
                  t.min() > -1e-3)


TESTS = [('However the trace is drawn', drawn), ('Cell size', cells),
         ('By hand', by_hand), ('Mirrors', mirror), ('Linked faults', linked),
         ('Piles past a bend', piles), ('Edges of the grid', edges),
         ('Straight fault', straight), ('Motion along a line', oblique),
         ('Strip that opens or closes', strip),
         ('Pile pushed against a line', slide), ('Runs', runs)]


def main():
    p = argparse.ArgumentParser(description='Benchmarks of the faults')
    p.add_argument('--only', default='')
    only = [int(x) for x in p.parse_args().only.split(',') if x]
    for k, (name, fn) in enumerate(TESTS, 1):
        if only and k not in only:
            continue
        print(f'{k}. {name}')
        fn()
    print(f'\n{failures} failure(s)' if failures else '\nAll passed')
    return 1 if failures else 0


if __name__ == '__main__':
    sys.exit(main())
