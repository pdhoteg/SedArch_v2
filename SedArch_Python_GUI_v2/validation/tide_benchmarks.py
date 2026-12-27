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
"""Benchmarks of the tides (sedarch/processes/tides.py).

1. Water, along a closed straight channel of one depth: the flow at a section
   is the prism landward of it, so that the peak velocity is pi/2 times the
   prism over half a period and the depth.
2. Water, two channels of different depth between the same two deep places:
   the flows are as h^(5/3) (Manning, the same slope).
3. Load in a uniform current, taken up at one node and settling at one rate
   everywhere: its spread (variance) along and across the current is
   2 K (T/2) / S, for six directions of the current; a line of load gives
   exp(-|x| / L), L = sqrt(K (T/2) / S).
4. A straight channel with a sandy and muddy bed, 20 steps: mass is kept, both
   sides stay the same, and the grid turned by 90 degrees gives the same.
5. A random bed: mass is kept and turning by 90 degrees gives the same.
6. Half the step length changes the bed little, and half of that again less.
7. A deep pit in a shallow basin is not dug deeper than a node without it, and
   the current in it is slower than around it.
8. The bed: sand that stays behind protects the mud below it; pure mud is
   dug by what the current asks.
9. No load is left over where all water is fast; nothing settles above high
   water.
10. There is no cap: the solver gives the direct solution, from any first
    guess, for currents of 1 mm/s to 2 m/s side by side.
11. Load next to an open sea edge: what is laid and what leaves against the
    solution with clean water one node beyond the edge.
12. A shelf with three open edges: no heap of mud in its corners, where the
    current is 0 because the water leaves over two edges.

Run from the SedArch_Python_GUI_v2 folder:
    python3 validation/tide_benchmarks.py
"""

import math
import os
import sys
from types import SimpleNamespace

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from sedarch.core.strata import Strata  # noqa: E402
from sedarch.numerics import REAL  # noqa: E402
from sedarch.processes import tides  # noqa: E402

FAIL = []
HALF = 12.42 * 1800  # Half period (s)
SIZES = [0.2, 0.005]  # mm


def check(name, ok, text):
    print(f'{"ok  " if ok else "FAIL"} {name}: {text}')
    if not ok:
        FAIL.append(name)


def settings(**new):
    values = dict(range=3.0, time_curve=[], factor=5.0,
                  critical_velocity=np.array([0.5, 0.2]), period=12.42,
                  open_depth=10.0, excursion=0.0)
    values.update(new)
    return SimpleNamespace(**values)


def run(z, steps, dt, cs=500.0, rock=(0.5, 0.5), **new):
    """Tides on the bed z; returns the bed, the layers (m of each sediment)
    and the last velocity"""
    top = np.array(z, dtype=REAL)
    strata = Strata(*top.shape, np.array(rock))
    totals = tides.TideTotals()
    for k in range(steps):
        strata.open_layer()
        v = tides.move_by_tides(top, strata, cs, k * dt, (k + 1) * dt, 0.0,
                                SIZES, settings(**new), totals)
    return top, strata, v, totals


def flow(z, cs, rng=3.0, sea_depth=10.0):
    """Velocity of eq. 1 (m/s, mean over a half period) on the bed z"""
    nx, ny = z.shape
    flat = z.T.ravel().astype(float)
    hw, lw = rng / 2, -rng / 2
    sea = tides._sea_nodes(flat, nx, ny, hw, -sea_depth)
    wet = tides._reached(flat, sea, nx, ny, hw, tides._DX, tides._DY)
    h = 0.5 * (hw - np.maximum(flat, lw)) + np.maximum(lw - flat, 0)
    h = np.where(wet, np.maximum(h, tides.MIN_DEPTH), 0)
    source = np.where(wet, (hw - np.maximum(flat, lw)) * cs / HALF, 0)
    qx, qy, good = tides._flow(wet, sea, h, source, nx, ny)
    assert good
    return qx.reshape(ny, nx).T, qy.reshape(ny, nx).T


def bench_water():
    nx, ny, cs = 60, 7, 500.0
    z = np.full((nx, ny), 5.0)
    z[:, 1:-1] = -6.0
    z[-1, 1:-1] = -12.0
    qx, qy = flow(z, cs)
    x = np.arange(nx - 1) + 0.5  # Nodes landward of the middle of a node
    want = x * 3.0 * cs / HALF
    err = np.abs(qx[:-1, 1:-1] / want[:, None] - 1).max()
    check('1 straight channel', err < 1e-6 and np.abs(qy).max() < 1e-9,
          f'largest error of the flow {err:.1e}')

    # Water that enters at the closed end, two channels, one sea
    nx, ny = 140, 21
    z = np.full((nx, ny), 5.0)
    z[:20], z[-20:] = -30.0, -30.0
    z[20:-20, 3:8] = -4.0
    z[20:-20, 13:18] = -8.0
    h = np.where(z < 0, -z, 0.0).T.ravel()
    sea = np.zeros((nx, ny), bool)
    sea[-1] = True
    source = np.zeros((nx, ny))
    source[0] = 1.0
    qx, _, good = tides._flow(h > 0, sea.T.ravel(), h, source.T.ravel(), nx,
                              ny)
    qx = qx.reshape(ny, nx).T
    got = qx[70, 13:18].sum() / qx[70, 3:8].sum()
    want = 2 ** (5 / 3)
    check('2 two depths', good and abs(got / want - 1) < 0.01,
          f'flows in the ratio {got:.3f}, h^(5/3) gives {want:.3f}')


def cloud(angle, u, h, cs, share, nx, ny, line=None, at=None,
          open_edge=False):
    """Load of 1 m at the middle node, or in the whole middle row or column
    (line 0, 1; at: another row), of nx x ny nodes in a uniform current.
    open_edge: the last row is sea. Returns what is laid (m) and what left"""
    n = nx * ny
    wet = np.ones(n, bool)
    sea = np.zeros((nx, ny), bool)
    sea[-1] = open_edge
    depth = np.full(n, h)
    ux = np.full(n, u * math.cos(angle))
    uy = np.full(n, u * math.sin(angle))
    rows = tides._spreading(wet, depth, ux, uy, HALF, cs, 0.0, 1e12,
                            sea.T.ravel(), nx, ny)
    load = np.zeros((nx, ny))
    load[(nx // 2 if at is None else at) if line != 1 else slice(None),
         ny // 2 if line != 0 else slice(None)] = 1.0
    laid = np.zeros(n)
    left, good = tides._settle(*rows, depth, np.full(n, share),
                               load.T.ravel(), np.full(n, 1e9), laid)
    assert good
    return laid.reshape(ny, nx).T, left


def bench_cloud():
    u, h, cs, share, n = 0.3, 8.0, 1000.0, 0.6, 301
    along = u * u * HALF
    across = max(tides.ACROSS * h * tides.SHEAR * u, along / tides.FINEST**2)
    x = (np.arange(n) - n // 2) * cs
    X, Y = np.meshgrid(x, x, indexing='ij')
    worst = 0.0
    text = []
    for degrees in (0, 17, 45, 63, 90, 135):
        a = math.radians(degrees)
        c = cloud(a, u, h, cs, share, n, n)[0]
        s = X * math.cos(a) + Y * math.sin(a)
        t = -X * math.sin(a) + Y * math.cos(a)
        got = [(c * s * s).sum() / c.sum(), (c * t * t).sum() / c.sum(),
               (c * s * t).sum() / c.sum()]
        want = [2 * along * HALF / share, 2 * across * HALF / share]
        worst = max(worst, abs(got[0] / want[0] - 1),
                    abs(got[1] / want[1] - 1), abs(got[2]) / want[0])
        text.append(f'{degrees}: {math.sqrt(got[0]) / 1000:.3f} x '
                    f'{math.sqrt(got[1]) / 1000:.3f}')
    check('3 spread of a point', worst < 1e-4,
          f'standard deviation along x across (km) at the angles '
          f'{", ".join(text)}; exact {math.sqrt(want[0]) / 1000:.3f} x '
          f'{math.sqrt(want[1]) / 1000:.3f}; largest error {worst:.1e}')
    # A line of load across the current, and one along it
    for name, k, line in (('along', along, 0), ('across', across, 1)):
        errs = []
        for cs in (500.0, 250.0):
            shape = (801, 9) if line == 0 else (9, 801)
            c = cloud(0.0, u, h, cs, share, *shape, line)[0]
            c = c[:, 4] if line == 0 else c[4]
            length = math.sqrt(k * HALF / share)
            x = (np.arange(801) - 400) * cs
            want = cs / (2 * length) * np.exp(-np.abs(x) / length)
            errs.append(np.abs(c - want).max() / want.max())
        check(f'3 line, {name} the current', errs[1] < 0.01 and
              errs[1] < errs[0] / 3,
              f'L = {length / 1000:.2f} km, largest error '
              f'{100 * errs[0]:.3f} % with 500 m nodes, '
              f'{100 * errs[1]:.3f} % with 250 m')


def bench_edge():
    """A line of load at the distance a from clean water: images give
    (exp(-|x| / L) - exp(-(a + distance to the clean water) / L)) / (2 L) and
    exp(-a / L) of it leaves. In the middle row of a strip so wide that its
    closed sides, which a slanted current runs into, do not matter"""
    u, h, share, a = 0.3, 8.0, 0.6, 10000.0
    along = u * u * HALF
    across = max(tides.ACROSS * h * tides.SHEAR * u, along / tides.FINEST**2)
    for degrees in (0, 30, 90):
        angle = math.radians(degrees)
        k = along * math.cos(angle) ** 2 + across * math.sin(angle) ** 2
        length = math.sqrt(k * HALF / share)
        want_left = math.exp(-a / length)
        errs, lost = [], []
        for cs in (500.0, 250.0):
            nx = int(100000 / cs)
            at = nx - int(a / cs)  # Clean water is one node beyond the edge
            ny = 9 if degrees % 90 == 0 else int(100000 / cs) + 1
            c, left = cloud(angle, u, h, cs, share, nx, ny, 0, at, True)
            to_sea = (nx - np.arange(nx)) * cs
            want = cs / (2 * length) * (np.exp(-np.abs(to_sea - a) / length) -
                                        np.exp(-(to_sea + a) / length))
            row = c[:, ny // 2]
            errs.append(np.abs(row - want).max() / want.max())
            lost.append(1 - row.sum())
            assert abs(c.sum() + left - ny) < 1e-9 * ny
        check(f'11 open edge, current at {degrees} degrees to its normal',
              errs[1] < 0.03 and abs(lost[1] - want_left) < 0.002 and
              abs(lost[1] - want_left) < abs(lost[0] - want_left),
              f'L = {length / 1000:.2f} km, largest error of what is laid '
              f'{100 * errs[1]:.3f} %, {100 * lost[1]:.3f} % leaves, exact '
              f'{100 * want_left:.3f} %')


def balance(z, top, strata, totals, cs=500.0, rock=(0.5, 0.5)):
    """Error of the volume of the bed and what left (part of what moved) and
    of that of each sediment: all in the layers and all that left came from
    the basement, in its parts"""
    left = totals.lost_each / cs**2
    held = strata.store[:, :strata.count].sum(axis=(0, 1), dtype=float) + left
    return max(abs((top - z).sum() + left.sum()) / np.abs(top - z).sum(),
               np.abs(held / held.sum() - np.array(rock)).max())


def channel(n=60, wide=21):
    z = np.full((n, wide), 4.0)
    y = np.abs(np.arange(wide) - wide // 2) / (wide // 2)
    z[:] = (-6.0 + 10.0 * y ** 2)[None, :]
    z[-4:] = -14.0
    return z


def bench_channel():
    z = channel()
    top, strata, v, t = run(z, 20, 0.01)
    err = balance(z, top, strata, t)
    moved = np.abs(top - z).max()
    check('4 mass', t.eroded > 0 and err < 1e-10,
          f'volume error {err:.1e} of the bed moved, largest change '
          f'{moved:.2f} m, {t.lost_each.sum() / t.eroded:.0%} of what is '
          'taken up leaves')
    side = np.abs(top - top[:, ::-1]).max()
    check('4 both sides the same', side < 1e-6, f'largest difference '
          f'{side:.1e} m')
    turned = run(np.rot90(z), 20, 0.01)[0]
    diff = np.abs(np.rot90(turned, -1) - top).max()
    check('4 turned by 90 degrees', diff < 1e-6, f'largest difference '
          f'{diff:.1e} m')


def bench_corner():
    # The tide of a bay runs over a shelf that is open on three sides
    z = np.full((60, 41), 5.0)
    z[:40, 1:-1] = -8.0
    z[40:] = -20.0
    top, strata, v, t = run(z, 10, 0.01, cs=2000.0, factor=30.0)
    rise = top - z
    corner = rise[-4:, :4].max()
    check('12 corners of the shelf', v[-1, 0] < 0.01 and
          corner < 1.5 * rise[-4:, 4:-4].max(),
          f'velocity in the corner {v[-1, 0]:.3f} m/s, bed up by '
          f'{corner:.2f} m there and by {rise[-4:, 4:-4].max():.2f} m along '
          f'the edge between, {t.lost_each.sum() / t.eroded:.0%} of what is '
          'taken up leaves')


def rough(seed=3):
    rng = np.random.default_rng(seed)
    z = channel(50, 41) + rng.normal(0, 0.8, (50, 41))
    return z


def bench_rough():
    z = rough()
    top, strata, v, t = run(z, 1, 0.01)
    err = balance(z, top, strata, t)
    check('5 mass', t.eroded > 0 and err < 1e-10, f'volume error {err:.1e} '
          'of the bed moved')
    # The turned grid is another order of nodes: the same to the solver
    turned, _, _, t2 = run(np.rot90(z), 1, 0.01)
    diff = np.abs(np.rot90(turned, -1) - top).max()
    diff = max(diff, np.abs(t2.lost_each / t.lost_each - 1).max())
    check('5 turned by 90 degrees', diff < 1e-5, f'largest difference '
          f'{diff:.1e} m, bed changes up to {np.abs(top - z).max():.2f} m')


def bench_steps():
    z = rough()
    beds = [run(z, n, 0.2 / n)[0] for n in (10, 20, 40)]
    size = np.abs(beds[-1] - z).mean()
    a = np.abs(beds[0] - beds[1]).mean() / size
    b = np.abs(beds[1] - beds[2]).mean() / size
    check('6 half the step', b < 0.65 * a and b < 0.15,
          f'mean difference {100 * a:.1f} % of the mean bed change from 10 '
          f'to 20 steps, {100 * b:.1f} % from 20 to 40')


def bench_pit():
    z = np.full((61, 41), 5.0)
    z[:, 1:-1] = -8.0
    z[0], z[-1, 1:-1] = 5.0, -12.0
    plain = run(z, 1, 0.01)
    pit = z.copy()
    pit[30, 20] = -40.0
    top, _, v, _ = run(pit, 1, 0.01)
    around = v[29:32, 19:22].copy()
    around[1, 1] = 0
    check('7 pit', v[30, 20] < plain[2][30, 20] and
          top[30, 20] >= pit[30, 20] - 0.01 and
          around.max() < 2 * plain[2][30, 20],
          f'velocity in the pit {v[30, 20]:.2f} m/s, around it up to '
          f'{around.max():.2f}, without a pit {plain[2][30, 20]:.2f}; bed '
          f'change in the pit {top[30, 20] - pit[30, 20]:+.2f} m')


def dig(layers, want, deepest, rock=(1.0, 0.0), mixing=0.1):
    lay = np.array(layers, dtype=REAL)
    taken = np.zeros(2)
    lost = tides._dig(lay, len(lay), np.array(rock, REAL), np.array(want),
                      np.array(deepest), mixing, taken, np.zeros(2, REAL))
    return lay, taken, lost


def bench_bed():
    # From the bottom up: 5 m of mud, 1 m of sand, 0.05 m of mud
    layers = [[0, 5.0], [1.0, 0], [0, 0.05]]
    _, taken, _ = dig(layers, [0.0, 3.0], [0.0, 9.0])
    ok = np.allclose(taken, [0, 0.05])
    _, mixed, _ = dig([[1.0, 4.0]], [0.0, 9.0], [0.0, 9.0])
    ok = ok and np.allclose(mixed, [0, 0.4])  # 0.1 m of sand stays behind
    _, mud, _ = dig([[0, 5.0]], [0.0, 3.0], [0.0, 9.0])
    ok = ok and np.allclose(mud, [0, 3.0])
    _, deep, _ = dig([[0, 5.0]], [0.0, 3.0], [0.0, 1.5])
    ok = ok and np.allclose(deep, [0, 1.5])
    lay, rock, _ = dig([[0, 0.0]], [0.0, 3.0], [0.0, 9.0], (0.5, 0.5))
    ok = ok and np.allclose(rock, [0, 0.1]) and np.allclose(lay, [[0.1, 0]])
    check('8 bed', ok, f'mud taken above and below sand {taken[1]:.2f} m, '
          f'from one part of sand in four of mud {mixed[1]:.2f}, from mud '
          f'{mud[1]:.2f}, down to its depth {deep[1]:.2f}, from the basement '
          f'{rock[1]:.2f}')


def bench_no_quiet():
    n = 15
    wet = np.ones(n * n, bool)
    depth = np.full(n * n, 5.0)
    rows = tides._spreading(wet, depth, np.full(n * n, 0.5), np.zeros(n * n),
                            HALF, 1000.0, 0.0, 1e12, np.zeros(n * n, bool), n, n)
    load = np.random.default_rng(1).random(n * n)
    laid = np.zeros(n * n)
    left, good = tides._settle(*rows, depth, np.zeros(n * n), load,
                               np.full(n * n, 9.0), laid)
    check('9 no quiet water', good and left == 0 and
          np.allclose(laid, load, atol=0, rtol=1e-12),
          'the load goes back to where it came from')
    sea = np.zeros((n, n), bool)
    sea[:, -1] = True  # x is the second axis here
    rows = tides._spreading(wet, depth, np.full(n * n, 0.5), np.zeros(n * n),
                            HALF, 1000.0, 0.0, 1e12, sea.ravel(), n, n)
    left, good = tides._settle(*rows, depth, np.zeros(n * n), load,
                               np.full(n * n, 9.0), laid)
    check('9 no quiet water, a sea edge', good and laid.max() == 0 and
          abs(left / load.sum() - 1) < 1e-12, 'all the load leaves')
    rows = tides._spreading(wet, depth, np.full(n * n, 0.5), np.zeros(n * n),
                            HALF, 1000.0, 0.0, 1e12, np.zeros(n * n, bool), n,
                            n)
    load *= 0.2
    share = np.zeros(n * n)
    share[:20] = 0.5
    room = np.full(n * n, 6.0)
    room[:10] = 0.5
    room[10:12] = 0.0
    _, good = tides._settle(*rows, depth, share, load, room, laid)
    check('9 high water', good and (laid <= room * (1 + 1e-9)).all() and
          abs(laid.sum() / load.sum() - 1) < 1e-12 and laid[20:].max() == 0,
          f'{laid.sum():.3f} m laid of {load.sum():.3f} m, no node above its '
          'room')


def bench_solver():
    n = 40
    rng = np.random.default_rng(7)
    a = 2 * math.pi * rng.random(n * n)
    u = 10 ** rng.uniform(-3, 0.3, n * n)
    depth = rng.uniform(0.5, 20, n * n)
    rows = tides._spreading(np.ones(n * n, bool), depth, u * np.cos(a),
                            u * np.sin(a), HALF, 1000.0, 0.0, 1e12,
                            np.zeros(n * n, bool), n, n)
    start, col, val, diag, _ = rows
    sink = np.where(rng.random(n * n) < 0.01, 0.1, 0.0)
    diag = diag + sink
    b = rng.random(n * n)
    x, y = np.zeros(n * n), rng.random(n * n) * 1e3
    z, flow = np.zeros(n * n), np.empty(val.size)
    good = [tides._solve(start, col, val, diag, sink, b, x, flow, False),
            tides._solve(start, col, val, diag, sink, b, y, flow, False),
            tides._solve(start, col, val, diag, sink, b, z, flow, True)]
    full = np.diag(diag)
    for i in range(n * n):
        np.add.at(full[i], col[start[i]:start[i + 1]],
                  val[start[i]:start[i + 1]])
    exact = np.linalg.solve(full, b)
    err = max(np.abs(v / exact - 1).max() for v in (x, y, z))
    check('10 solver', min(good) > 0 and good[2] == 2 and err < 1e-5,
          'two first guesses and by elimination, largest difference from a '
          f'full matrix {err:.1e}')


def through(depth, column):
    """The flow with the sea along the east edge and a source of 1 at every
    other wet node: (solved, what crosses each of the columns, what the wet
    nodes west of it send). depth (nx, ny): 0 is dry"""
    nx, ny = depth.shape
    flat = depth.T.ravel()
    wet = flat > 0
    sea = wet & (np.arange(nx * ny) % nx == nx - 1)
    source = np.where(wet & ~sea, 1.0, 0.0)
    qx, qy, good = tides._flow(wet, sea, flat, source, nx, ny)
    qx = qx.reshape(ny, nx)
    source = source.reshape(ny, nx)
    # The flow of a node is the mean of what crosses its west and east side
    return good, np.array([qx[:, c].sum() for c in column]), np.array(
        [source[:, :c].sum() + 0.5 * source[:, c].sum() for c in column])


def bench_contrast():
    """Nearly dry ground beside deep water: the flow through every column is
    the water that comes from behind it, whatever the depths"""
    rng = np.random.default_rng(4)
    nx, ny = 60, 40
    # A shelf that falls to 530 m; behind a gap nearly dry ground, 0.1 m, with
    # pools of 17 m
    x = np.arange(nx)[:, None] * np.ones((1, ny))
    shelf = np.where(x < 30, 0.1, 0.1 + 530 * ((x - 30) / 29) ** 2)
    shelf[5:15, 5:20] = shelf[12:24, 24:36] = 17.0
    shelf[29] = 0.0
    shelf[29, 20] = 0.1
    shelf *= np.exp(0.2 * rng.standard_normal((nx, ny)))
    shelf = np.where(shelf > 0, np.maximum(shelf, 0.1), 0.0)
    gap = np.full((nx, ny), 4000.0)  # An ocean behind a gap one node wide
    gap[30:33] = 0.0
    gap[30:33, 20] = 0.05
    noise = np.exp(rng.uniform(np.log(0.05), np.log(4000), (nx, ny)))
    noise[:-1][rng.random((nx - 1, ny)) < 0.2] = 0.0
    z = np.where(noise > 0, -noise, 10.0).T.ravel()  # Only what the sea joins
    sea = (z < 0) & (np.arange(nx * ny) % nx == nx - 1)
    joined = tides._reached(z, sea, nx, ny, 0.0, tides._DX, tides._DY)
    noise = np.where(joined.reshape(ny, nx).T, noise, 0.0)
    for name, depth in (('shelf and pools, 0.1 to 530 m', shelf),
                        ('ocean behind a gap, 0.05 to 4000 m', gap),
                        ('noise and islands, 0.05 to 4000 m', noise)):
        good, got, exact = through(depth, range(1, nx - 1))
        err = np.abs(got / exact - 1).max()
        check('13 ' + name, good and err < 1e-7,
              ('' if good else 'not solved, ') +
              f'largest error of the flow through a column {err:.1e}')


def main():
    bench_water()
    bench_cloud()
    bench_edge()
    bench_channel()
    bench_corner()
    bench_rough()
    bench_steps()
    bench_pit()
    bench_bed()
    bench_no_quiet()
    bench_solver()
    bench_contrast()
    print(f'\n{len(FAIL)} failed' + (': ' + ', '.join(FAIL) if FAIL else ''))
    return 1 if FAIL else 0


if __name__ == '__main__':
    sys.exit(main())
