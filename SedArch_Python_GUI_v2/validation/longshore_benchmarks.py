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
"""Benchmarks of the longshore currents and drift
(processes/wave_currents.py, [wave_currents]).

  python3 validation/longshore_benchmarks.py [--no-numba] [--only N,N]

 1. Current at the breaker line (eq. 1) against a hand value.
 2. Profile across the shore (eqs. 2 and 3) against a finite-difference
    solution of eq. 11 of Longuet-Higgins (1970, part 2), which keeps V and
    its slope continuous at the breaker, against his table 1 and his total
    water transport Q0 / (1 - P) (eq. 42); P = 2/5 refused.
 3. Waves straight onto a beach: no current and no drift, with synthetic
    waves and with both wave models.
 4. CERC drift on a straight beach (eq. 5) against a hand value, all of it
    across the shore; most at 45 degrees; a surf zone narrower than a cell
    all in the shore cell; breaker height from the power.
 5. A straight uniform beach between open edges neither loses nor gains.
 6. Mass of each sediment over a headland coast, with both wave models and
    with closed edges: 1e-9 of the volume moved.
 7. A spit grows downdrift of a headland.
 8. Halving and doubling the sub-steps (CHANGE) and the smoothing
    (SMOOTHING): the differences of the deposit of case 7.
 9. The same run twice and after a restart: the same bytes; with and
    without numba: the same surface and sediments (without a river:
    the rivers differ in the last digit) and the same bend of sand and mud.
10. The old keys factor, sed_factor and max_depth are refused.
11. A uniform beach of pure sand stays uniform; unevenness does not grow
    under waves at a low angle and does at 60 degrees.
12. A plane beach at 45 degrees to the grid stays as it is.
13. A bend of the shore spreads at the rate of linear theory.
14. The bed converges as the sub-steps shrink.
15. Mass of each sediment with the long sub-steps of the implicit scheme.
16. Sand that goes round in a loop of the flow: a cell passes on in a
    sub-step what comes to it in the same sub-step, and no sand is lost.
17. What comes in over an open edge: nothing by default; all of a given
    supply, no more; the shore of cases 5 to 15 that continues beyond the
    edges is asked for. Balance, sources and refused settings.
"""

from __future__ import annotations

import argparse
import hashlib
import math
import os
import subprocess
import sys
import tempfile
import time

import numpy as np

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
sys.path.insert(0, ROOT)
if '--no-numba' in sys.argv:
    sys.modules['numba'] = None

from sedarch._jit import HAVE_NUMBA  # noqa: E402
from sedarch.config import RunConfig, WaveGroup  # noqa: E402
from sedarch.core.curves import Curve  # noqa: E402
from sedarch.core.strata import Strata  # noqa: E402
from sedarch.io.result_file import read_result  # noqa: E402
from sedarch.processes import wave_currents as W  # noqa: E402

failures = 0


def check(ok, text):
    global failures
    failures += not ok
    print(f'  {"ok  " if ok else "FAIL"}   {text}')


def note(text):
    print(f'  note   {text}')


DIAMETERS = np.array([2.0, 0.25, 0.02])
DX = 100.0


# 1 -----------------------------------------------------------------------

def breaker_current():
    hb, s, sine = 2.0, 0.02, 0.1
    hand = 5 * math.pi / 8 * 0.41 / 0.010 * math.sqrt(9.81 * 2.0) * \
        0.02 * 0.1
    got = W.breaker_velocity(hb, s, sine)
    check(abs(got / hand - 1) < 1e-12, f'v0 {got:.6f} m/s (by hand '
          f'{hand:.6f})')


# 2 -----------------------------------------------------------------------

def solve_eq11(P, n=6000):
    """P d/dX (X^(5/2) dV/dX) - X^(1/2) V = -X^(3/2) inside X < 1, 0
    outside, on a grid even in ln X from 1e-7 to 1000; V = 0 at both ends.
    Returns X, V"""
    t = np.linspace(math.log(1e-7), math.log(1e3), n)
    h = t[1] - t[0]
    x = np.exp(t)
    # P d/dt (X^(3/2) V_t) - X^(3/2) V = -X^(5/2) (X < 1); the flux between
    # two nodes is taken half way
    half = np.exp(1.5 * (t[:-1] + h / 2))
    lower = P * half[:-1] / h ** 2
    upper = P * half[1:] / h ** 2
    mid = x[1:-1] ** 1.5
    diag = -(lower + upper) - mid
    # the cell of a node around the breaker is split at X = 1
    part = np.clip((0.0 - (t[1:-1] - h / 2)) / h, 0.0, 1.0)
    rhs = -part * x[1:-1] ** 2.5
    m = n - 2
    c, d = np.zeros(m), np.zeros(m)
    c[0], d[0] = upper[0] / diag[0], rhs[0] / diag[0]
    for i in range(1, m):
        den = diag[i] - lower[i] * c[i - 1]
        c[i] = upper[i] / den
        d[i] = (rhs[i] - lower[i] * d[i - 1]) / den
    v = np.zeros(m)
    v[-1] = d[-1]
    for i in range(m - 2, -1, -1):
        v[i] = d[i] - c[i] * v[i + 1]
    return x[1:-1], v


def profiles():
    worst = 0.0
    for P in (0.05, 0.1, 0.2, 0.3, 0.39):
        x, v = solve_eq11(P)
        keep = (x > 1e-3) & (x < 5.0)
        err = np.abs(W.profile(x[keep], P) - v[keep]).max()
        worst = max(worst, err)
    check(worst < 2e-3, f'eqs. 2 and 3 against eq. 11 solved on a grid: '
          f'largest difference {worst:.1e} of v0')
    a, p1, p2, b1, b2, total = W.profile_constants(0.1)
    x = np.linspace(0, 1, 2000001)
    v = W.profile(x, 0.1)
    got = (W.profile(1.0, 0.1), np.trapezoid(v, x), v.max(), x[v.argmax()])
    paper = (0.3077, 0.3736, 0.5173, 0.6466)  # table 1, log P = -1
    check(np.abs(np.array(got) - paper).max() < 2e-4,
          'P = 0.1: V_B, mean, V_max, X_m ' +
          ' '.join(f'{g:.4f}' for g in got) + ' (table 1: ' +
          ' '.join(f'{q:.4f}' for q in paper) + ')')
    for P in (0.1, 0.3):
        x = np.concatenate([np.linspace(0, 1, 200001),
                            np.exp(np.linspace(0, math.log(1e4),
                                               400001))[1:]])
        vx = W.profile(x, P) * x
        q = 3 * np.trapezoid(vx, x)
        check(abs(q * (1 - P) - 1) < 2e-2,
              f'P = {P}: water transport {q:.4f} Q0 (eq. 42: '
              f'{1 / (1 - P):.4f})')
    share = W.profile_share(np.array([0.0, 0.5, 1.0, 3.0, 1e9]), 0.2)
    check(share[0] == 0 and abs(share[-1] - 1) < 1e-9 and
          np.all(np.diff(share) > 0), 'the share of the integral rises from '
          '0 to 1')
    refused = []
    for P in (0.0, 0.4, 0.5):
        try:
            W.profile_constants(P)
        except ValueError:
            refused.append(P)
    check(refused == [0.0, 0.4, 0.5], 'P = 0, 0.4 and 0.5 refused')


# Synthetic waves and coasts ------------------------------------------------

def settings(**kw):
    cfg = RunConfig()
    cfg.wave_currents.on = True
    # a shore that runs on beyond the edges; case 17 has the default
    cfg.wave_currents.inflow = ['continues'] * 4
    for k, v in kw.items():
        setattr(cfg.wave_currents, k, v)
    return cfg


def beach(nx=60, ny=20, slope=0.01, shore=40.3):
    """z rising to the east at slope, the shoreline at cell shore"""
    x = np.arange(nx)[:, None] * DX * np.ones((1, ny))
    return slope * (x - shore * DX)


def waves_at(top, theta, hs, gamma=0.78, share=1.0, down=1.0):
    """Waves of breaking height hs whose crests make theta (degrees) with a
    beach that rises to the east, with a speed such that theta is theta_b"""
    hb = hs / gamma
    power = hs ** 2.5 * W.RHO * W.G ** 1.5 / (16 * math.sqrt(gamma))
    a = math.radians(theta)
    dx = np.full(top.shape, math.cos(a))
    dy = np.full(top.shape, down * math.sin(a))
    speed = np.full(top.shape, math.sqrt(W.G * hb))
    return [(share, np.full(top.shape, power), dx, dy, speed)]


def column_drift(top, theta, hs, cfg):
    """The drift (m3/s) across one row of cells, eq. 5 taken up"""
    qx, qy, vx, vy = W.longshore(top, DX, 0.0, waves_at(top, theta, hs), cfg)
    return float(qy[:, 10].sum()) * DX, qx, qy, vx, vy


def hand_q(hs, theta):
    return 0.39 * 1025 * math.sqrt(9.81) / (16 * math.sqrt(0.78) * 1625) * \
        hs ** 2.5 * math.sin(2 * math.radians(theta))


# 3 -----------------------------------------------------------------------

def normal_incidence():
    cfg = settings()
    top = beach()
    _, qx, qy, vx, vy = column_drift(top, 0.0, 2.0, cfg)
    big = max(np.abs(a).max() for a in (qx, qy, vx, vy))
    check(big < 1e-12, f'synthetic waves head on: largest {big:.1e}')
    # A real wave model on a beach facing west, waves from the west. Inner
    # rows: the sides of the grid are not a straight coast
    for name, transport in (('average', 'average'), ('shoreface',
                                                    'shoreface')):
        cfg = settings()
        cfg.wave_fronts.transport = transport
        cfg.wave_fronts.roughness = 6.25e-4
        cfg.waves = [group(270)]
        st = strata(top, [0.0, 1.0, 0.0])
        f = W.run_waves(top, st, DX, 0.0, 0.0, cfg, DIAMETERS)
        qx, qy = W.longshore(top, DX, 0.0, f, cfg)[:2]
        col = slice(5, -5)
        big = np.abs(qy[:, col]).max()
        cfg.waves = [group(240)]
        g = W.run_waves(top, st, DX, 0.0, 0.0, cfg, DIAMETERS)
        oblique = np.abs(W.longshore(top, DX, 0.0, g, cfg)[1][:, col]).max()
        check(big < 1e-6 * oblique, f'{name}: waves head on drive '
              f'{big:.1e} m2/s ({oblique:.1e} at 30 degrees)')


def group(azimuth, amplitude=1.0, period=8.0):
    g = WaveGroup()
    g.factor, g.sed_factor = 1.0, 0.0
    g.sources = np.array([[azimuth], [amplitude], [period]], float)
    g.time_curve = Curve()
    return g


def strata(top, fractions, cover=5.0, basement=None):
    """Strata with cover m of sand fractions over basement"""
    st = Strata(top.shape[0], top.shape[1],
                np.array([0.0, 1.0, 0.0]) if basement is None else basement)
    st.open_layer()
    st.as_map(st.store[:, 0])[:] = cover * np.array(fractions)
    return st


# 4 -----------------------------------------------------------------------

def straight_beach():
    cfg = settings()
    top = beach()
    got, *_ = column_drift(top, 10.0, 2.0, cfg)
    check(abs(got / hand_q(2.0, 10.0) - 1) < 0.01,
          f'H_sb 2 m at 10 degrees: {got:.5f} m3/s ({hand_q(2.0, 10.0):.5f} '
          'by hand)')
    by_angle = [column_drift(top, t, 2.0, cfg)[0] for t in (30, 45, 60)]
    check(by_angle[1] > by_angle[0] and by_angle[1] > by_angle[2],
          'most at 45 degrees: ' + ' '.join(f'{v:.4f}' for v in by_angle))
    steep = beach(slope=0.3)  # h_b 2.6 m in 8.5 m, less than a cell
    q, qx, qy, *_ = column_drift(steep, 10.0, 2.0, cfg)
    shore = int(np.flatnonzero(steep[:, 10] < 0)[-1])
    check(qy[shore, 10] * DX / hand_q(2.0, 10.0) > 0.97,
          f'surf zone narrower than a cell: {qy[shore, 10] * DX / q:.4f} of '
          'the drift in the shore cell')
    hs = W.breaker_height(2.0 ** 2.5 * W.RHO * W.G ** 1.5 /
                          (16 * math.sqrt(0.78)), 0.78)
    check(abs(hs - 2.0) < 1e-12, 'the breaking height from the power')


# 5 -----------------------------------------------------------------------

def uniform_beach():
    cfg = settings()
    top = beach(ny=30)
    st = strata(top, [0.1, 0.8, 0.1])
    before = st.store[:, :st.count].sum(axis=1).copy()
    z = top.copy()

    def waves(surface):
        return waves_at(surface, 25.0, 2.0)

    r = W.move_by_longshore(z, st, DX, 0.0, 0.01, 0.0, waves, cfg,
                            DIAMETERS)
    after = st.store[:, :st.count].sum(axis=1)
    moved = r['moved']
    check(moved > 0 and np.abs(z - top).max() < 1e-9 and
          np.abs(after - before).max() < 1e-9,
          f'{moved:.3g} m3 moved in {r["steps"]} sub-steps, the bed changed '
          f'at most {np.abs(z - top).max():.1e} m')
    check(np.abs(r['got'] - r['lost']).max() < 1e-9 * moved,
          f'in over one edge as out over the other: {r["got"][1]:.6g} m3 of '
          'sand each')


# 6, 7, 8 -------------------------------------------------------------------

def headland(nx=60, ny=80):
    """A coast that runs north to south, land to the east, a headland in the
    middle that juts west; waves from the south-west"""
    x = np.arange(nx)[:, None] * DX * np.ones((1, ny))
    y = np.ones((nx, 1)) * np.arange(ny)[None, :] * DX
    bulge = 1500.0 * np.exp(-((y - 3000.0) / 700.0) ** 2)
    return np.clip(0.01 * (x - (4000.0 - bulge)), -25.0, 10.0)


def corner(nx=60, ny=80):
    """Land to the east: the shore 2 km from the west edge up to y = 3 km,
    then stepped back east to 4 km, a bay; drift northward runs on past the
    corner"""
    x = np.arange(nx)[:, None] * DX * np.ones((1, ny))
    y = np.ones((nx, 1)) * np.arange(ny)[None, :] * DX
    shore = 2000.0 + 2000.0 / (1.0 + np.exp(-(y - 3000.0) / 200.0))
    return np.clip(0.01 * (x - shore), -20.0, 10.0)


def drift_run(cfg, years=20.0, top=None, fractions=(0.1, 0.8, 0.1),
              basement=None, closed=(False,) * 4):
    top = headland() if top is None else top
    st = strata(top, fractions, cover=3.0, basement=basement)
    z = top.copy()

    def waves(surface):
        return W.run_waves(surface, st, DX, 0.0, 0.0, cfg, DIAMETERS)

    r = W.move_by_longshore(z, st, DX, 0.0, years * 1e-3, 0.0, waves, cfg,
                            DIAMETERS, closed=closed)
    return top, z, st, r


def headland_cfg(transport='average', azimuth=225):
    cfg = settings()
    cfg.wave_fronts.transport = transport
    cfg.wave_fronts.roughness = 6.25e-4
    cfg.waves = [group(azimuth, 1.0)]
    return cfg


def mass_balance():
    for name, transport, closed, basement in (
            ('average, open', 'average', (False,) * 4, None),
            ('average, closed', 'average', (True,) * 4, None),
            ('average, sandy rock', 'average', (False,) * 4,
             np.array([0, 1.0, 0])),
            ('average, mixed rock', 'average', (False,) * 4,
             np.array([0.2, 0.4, 0.4])),
            ('shoreface, open', 'shoreface', (False,) * 4, None)):
        cfg = headland_cfg(transport)
        top, z, st, r = drift_run(cfg, years=2.0, basement=basement,
                                  closed=closed)
        area = DX * DX
        lay = st.store[:, :st.count].sum(axis=1)
        change = (lay - 3.0 * np.array([0.1, 0.8, 0.1])).sum(axis=0) * area
        cover = st.store[:, :st.count].sum(axis=(1, 2)).reshape(80, 60).T
        worn = (cover - 3.0 - (z - top)).sum() * area
        rock = np.array([0, 1.0, 0]) if basement is None else basement
        rest = change - r['got'] + r['lost'] - worn * rock
        err = np.abs(rest).max() / max(r['moved'], 1.0)
        extra = ''
        if closed == (True,) * 4:
            check(np.abs(r['got']).max() + np.abs(r['lost']).max() == 0,
                  'closed edges: nothing in or out')
        check(err < 1e-9 and np.abs(lay.min()) >= 0,
              f'{name}: {r["moved"]:.3g} m3 moved, rock worn {worn:.3g} m3, '
              f'balance error {err:.1e}{extra}')
        if basement is not None and basement[0] > 0:
            check(abs(worn) < 1e-3, 'rock that holds gravel or mud is not '
                  'worn')
        gravel = np.abs(change[0]) + np.abs(change[2])
        check(gravel < 1e-6 * max(r['moved'], 1.0),
              'gravel and mud stay (change ' f'{gravel:.1e} m3)')


def spit():
    cfg = headland_cfg()
    top, z, st, r = drift_run(cfg, years=30.0, top=corner())
    dz = z - top
    y = np.ones((60, 1)) * np.arange(80)[None, :]
    x = np.arange(60)[:, None] * np.ones((1, 80))
    # the bay north of the corner, west of its own shore
    bay = (y > 32) & (x < 40) & (dz > 0)
    south = (y < 28) & (dz > 0)
    check(dz[bay].sum() > 0 and bay.any(), 'sand builds in the bay north of '
          'the corner')
    note(f'raised in the bay {dz[bay].sum():.0f} m, south of the corner '
         f'{dz[south].sum():.0f} m (sums over the cells)')
    tip = np.argwhere(bay & (dz > 1.0) & (top < -5.0))
    check(len(tip) > 0, 'a deposit over deep water: the spit, up to '
          f'{dz[bay].max():.1f} m thick, to row '
          f'{tip[:, 1].max() if len(tip) else -1} (corner 30)')
    wet = top < 0
    check((z[wet] <= 0.1).all(), 'no cell under water rose above the sea by '
          f'more than 0.1 m (highest {z[wet].max():.2f} m)')


def refinement():
    base = dict(CHANGE=W.CHANGE, SMOOTHING=W.SMOOTHING)
    out = {}
    try:
        for name, key, value in (('base', None, None),
                                 ('sub-steps half', 'CHANGE', W.CHANGE / 2),
                                 ('sub-steps twice', 'CHANGE', W.CHANGE * 2),
                                 ('smoothing half', 'SMOOTHING', 100.0),
                                 ('smoothing twice', 'SMOOTHING', 400.0)):
            W.CHANGE, W.SMOOTHING = base['CHANGE'], base['SMOOTHING']
            if key:
                setattr(W, key, value)
            top, z, st, r = drift_run(headland_cfg(), years=10.0)
            out[name] = (z - top, r)
        W.CHANGE, W.SMOOTHING = base['CHANGE'], base['SMOOTHING']
        # the step halved: two calls of half the time. "average" computes its
        # waves once a call, "shoreface" also as the bed changes
        split = {}
        for name, transport, fractions, cover in (
                ('average', 'average', (0.0, 1.0, 0.0), 40.0),
                ('shoreface', 'shoreface', (0.0, 1.0, 0.0), 40.0),
                ('mixed', 'shoreface', (0.1, 0.8, 0.1), 3.0)):
            dz = []
            for parts in (1, 2):
                cfg = headland_cfg(transport)
                top = headland()
                st = strata(top, fractions, cover=cover)
                z = top.copy()

                def waves(surface):
                    return W.run_waves(surface, st, DX, 0.0, 0.0, cfg,
                                       DIAMETERS)

                for k in range(parts):
                    W.move_by_longshore(z, st, DX, 0.01 * k / parts,
                                        0.01 * (k + 1) / parts, 0.0, waves,
                                        cfg, DIAMETERS)
                dz.append(z - top)
            split[name] = np.abs(dz[1] - dz[0]).sum() / \
                np.abs(dz[0]).sum()
    finally:
        W.CHANGE, W.SMOOTHING = base['CHANGE'], base['SMOOTHING']
    ref = out['base'][0]
    total = np.abs(ref).sum()
    diffs = {}
    for name, (dz, r) in out.items():
        diffs[name] = np.abs(dz - ref).sum() / total
        note(f'{name}: {r["steps"]} sub-steps, moved {r["moved"]:.4g} m3, '
             f'bed change {np.abs(dz).sum():.0f} m (sum), differs from base '
             f'by {100 * diffs[name]:.1f} %, largest '
             f'{np.abs(dz - ref).max():.2f} m')
    check(diffs['sub-steps half'] < 0.12, 'sub-steps half: within 12 % '
          f'({100 * diffs["sub-steps half"]:.1f} %)')
    note(f'step half, "average" (waves once a call): differs by '
         f'{100 * split["average"]:.1f} %')
    # each call lays its mixing layer back into the one layer, which thins an
    # armour of gravel and mud: a longer step keeps it
    note(f'step half, "shoreface" with gravel and mud that armour the bed: '
         f'differs by {100 * split["mixed"]:.1f} %')
    check(split['shoreface'] < 0.12, 'step half, "shoreface": within 12 % '
          f'({100 * split["shoreface"]:.1f} %)')


# 9 -----------------------------------------------------------------------

RUN = '''title = "longshore test"
output = "{out}"
[grid]
cellside = 100
nx = 50
ny = 40
[bathymetry]
plane = {{ z0 = -25, slope_x = 0.01, slope_y = 0.0 }}
[sediments]
diameters = [2, 0.25, 0.02]
base_fractions = [0, 0.8, 0.2]
[time]
start = 0
step_duration = 0.002
step_count = 4
sealevel = 0
[[channel]]
factor = 1
sources = [[4800, 2000, 300, 0, 0.05, 0.005]]
[[wave]]
factor = 1
sed_factor = 0.1
sources = [[240, 1.0, 8]]
[wave_currents]
[checkpoint]
every = 2
keep = "all"
'''


def _sha(path):
    with open(path, 'rb') as f:
        return hashlib.sha256(f.read()).hexdigest()


def _cli(args, numba=True):
    code = ('import sys\n' +
            ("sys.modules['numba'] = None\n" if not numba else '') +
            f'sys.path.insert(0, {ROOT!r})\nfrom sedarch.cli import main\n'
            f'sys.exit(main({args!r}))\n')
    r = subprocess.run([sys.executable, '-c', code], cwd=ROOT,
                       capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def _same_bed(one, other):
    """The surfaces and sediments of two result files identical; the maps
    (the currents) within round-off"""
    a, b = read_result(one).layers, read_result(other).layers
    return len(a) == len(b) and all(
        np.array_equal(x.surface, y.surface) and np.array_equal(x.sed, y.sed)
        and all(np.allclose(x.maps[k], y.maps[k], rtol=0, atol=1e-12)
                for k in x.maps or {})
        for x, y in zip(a, b))


def repeat():
    with tempfile.TemporaryDirectory(prefix='long_') as d:
        got = {}
        dry = RUN[:RUN.index('[[channel]]')] + RUN[RUN.index('[[wave]]'):]
        for name, numba, text in (('a', True, RUN), ('b', True, RUN),
                                  ('c', False, dry), ('e', True, dry)):
            out = os.path.join(d, f'{name}.gridb')
            run = os.path.join(d, f'{name}.toml')
            with open(run, 'w') as f:
                f.write(text.format(out=out))
            code, log = _cli([run], numba)
            if code:
                check(False, log[-800:])
                return
            got[name] = out
            if name == 'a':
                for line in log.splitlines():
                    if 'wave currents carried' in line:
                        note(line.strip())
                        check(' moving 0 km3' not in line, 'the drift '
                              'moves sand of the river')
        check(_sha(got['a']) == _sha(got['b']), 'the same run twice: the '
              'same bytes')
        check(_same_bed(got['e'], got['c']), 'with and without numba: the '
              'same surface and sediments, the currents within 1e-12 m/s'
              if HAVE_NUMBA else 'numba is not installed')
        whole = _sha(got['a'])
        code, log = _cli(['--restart', os.path.join(d, 'a_2.ckpt'),
                          os.path.join(d, 'a.toml')])
        check(code == 0 and _sha(got['a']) == whole,
              'restart after step 2 of 4: the same bytes' +
              ('' if code == 0 else ': ' + log[-500:]))


        out = os.path.join(d, 'bend.npy')
        subprocess.run([sys.executable, os.path.abspath(__file__),
                        '--no-numba', '--bend', out], check=True, cwd=ROOT)
        one, other = np.load(out), bend()
        check(np.abs(one - other).max() < 1e-9 < 0.1 < np.abs(one).max(),
              'with and without numba: a bend of sand and mud that changes '
              f'by {np.abs(one).max():.1f} m the same within '
              f'{np.abs(one - other).max():.1e} m')


def bend():
    """The change of a bend of 100 m of sand and mud in 0.02 years"""
    top, z, st, r = sand_beach(25.0, 0.02, bump(30, 100.0, 300.0),
                               (0.0, 0.9, 0.1))
    return z - top


# 10 ----------------------------------------------------------------------

def old_keys():
    with tempfile.TemporaryDirectory(prefix='long_') as d:
        for key in ('factor = 0.1', 'sed_factor = 1000', 'max_depth = 10'):
            run = os.path.join(d, 'r.toml')
            with open(run, 'w') as f:
                f.write(RUN.format(out=os.path.join(d, 'r.gridb')).replace(
                    '[wave_currents]', f'[wave_currents]\n{key}'))
            code, log = _cli([run])
            line = [x for x in log.splitlines() if 'no longer used' in x]
            check(code != 0 and bool(line) and 'transport_coefficient' in
                  line[0], f'{key.split()[0]} refused: ' +
                  (line[0].strip()[:90] if line else log[-200:]))


# 11 to 15 ------------------------------------------------------------------

def sand_beach(theta, years, rise=None, fractions=(0.0, 1.0, 0.0), ny=30,
               change=None):
    """A beach with 20 m of cover over the same rock, waves of 2 m at theta
    degrees for years. rise: added to the bed at the start. Returns the bed
    at the start and at the end, the strata at the end and the result"""
    fractions = np.array(fractions)
    top = beach(ny=ny)
    if rise is not None:
        top = top + rise
    st = strata(top, fractions, cover=20.0, basement=fractions)
    z = top.copy()
    fields = waves_at(top, theta, 2.0)
    r = W.move_by_longshore(z, st, DX, 0.0, years * 1e-3, 0.0,
                            lambda s: fields, settings(), DIAMETERS,
                            change=change)
    return top, z, st, r


def relief(change):
    """The largest difference along the shore"""
    return float((change.max(axis=1) - change.min(axis=1)).max())


def uniform_sand():
    for years in (1.0, 10.0):
        top, z, st, r = sand_beach(25.0, years)
        check(relief(z - top) < 1e-6, f'pure sand, {years:g} years at 25 '
              f'degrees: relief along the shore {relief(z - top):.1e} m')
    # small unevenness under water must not grow at a low angle
    rough = 1e-3 * np.random.default_rng(1).standard_normal((60, 30))
    rough[beach(ny=30) > -0.1] = 0.0
    for theta in (10.0, 25.0, 40.0):
        top, z, st, r = sand_beach(theta, 1.0, rough)
        big = np.abs(z - beach(ny=30)).max() / np.abs(rough).max()
        check(big < 1.5, f'unevenness of 1 mm after 1 year at {theta:g} '
              f'degrees: {big:.2f} times that at the start')
    top, z, st, r = sand_beach(60.0, 1.0, rough)
    big = np.abs(z - beach(ny=30)).max() / np.abs(rough).max()
    check(big > 1.5, f'at 60 degrees bends of the shore grow (Ashton and '
          f'Murray 2006): {big:.0f} times')


def oblique_beach():
    n = 60
    i, j = np.meshgrid(np.arange(n), np.arange(n), indexing='ij')
    top = 0.01 * DX * ((i + j - 74.4) / math.sqrt(2.0) - 0.3)
    st = strata(top, [0.0, 1.0, 0.0], cover=20.0)
    z = top.copy()
    fields = waves_at(top, 45.0 + 25.0, 2.0)
    W.move_by_longshore(z, st, DX, 0.0, 2e-5, 0.0, lambda s: fields,
                        settings(), DIAMETERS)
    big = np.abs(z - top)[15:-15, 15:-15].max()
    check(big < 0.05, 'a plane beach at 45 degrees to the grid, 0.02 years: '
          f'the bed changed at most {big:.3f} m away from the edges')


def bump(ny, height, width):
    """A bend of the shore: all contours shifted seaward by height (m) at its
    middle, a Gaussian of the standard deviation width (m)"""
    y = (np.arange(ny) - (ny - 1) / 2) * DX
    return np.ones((60, 1)) * 0.01 * height * np.exp(-0.5 * (y / width) ** 2)


def spreading():
    """dV/dt = Q'/(1 - p) d2e/dy2 for the shift e of the contours, V the
    volume per length of shore, Q' = dQ/dtheta of eq. 5: the second moment
    of V along the shore grows at 2 Q' / (1 - p) times the integral of e
    (Pelnard-Considere 1956)"""
    ny, theta, years = 160, 10.0, 0.1
    height, width = 1.0, 800.0
    b = bump(ny, height, width)
    y = (np.arange(ny) - (ny - 1) / 2) * DX

    def spread(d):
        """The second moment (m5) about the middle of each row"""
        total = 0.0
        for row in d:
            v = row.sum()
            if v > 0:
                total += (row * (y - (row * y).sum() / v) ** 2).sum()
        return total * DX * DX

    slope_q = 2.0 * hand_q(2.0, 45.0) * math.cos(2 * math.radians(theta))
    want = 2.0 * slope_q / (1.0 - 0.4) * b[0].sum() / 0.01 * DX * \
        years * 1e-3 * W.SECONDS_PER_KA
    top, z, st, r = sand_beach(theta, years, b, ny=ny)
    got = spread(z - beach(ny=ny)) - spread(b)
    check(abs(got / want - 1.0) < 0.1, f'a bend of the shore spreads at '
          f'{got / want:.3f} of the rate of linear theory')
    check(z[39].max() - beach(ny=ny)[39, 0] < b.max(), 'and its height falls')


def converging():
    b = bump(80, 100.0, 500.0)
    runs = {}
    for change in (0.1, 0.05, 0.025, 0.00625):
        top, z, st, r = sand_beach(10.0, 0.05, b, ny=80, change=change)
        runs[change] = z - top
    ref = runs.pop(0.00625)
    err = [np.abs(d - ref).sum() / np.abs(ref).sum() for d in runs.values()]
    check(err[0] > err[1] > err[2] and err[2] < 0.02,
          'a bend of 100 m, CHANGE 0.1, 0.05 and 0.025 against 0.00625: ' +
          ', '.join(f'{100 * e:.2f}' for e in err) + ' %')


def conserving():
    for fractions in ((0.0, 1.0, 0.0), (0.1, 0.8, 0.1)):
        top, z, st, r = sand_beach(25.0, 1.0, bump(80, 100.0, 500.0),
                                   fractions, ny=80)
        lay = st.store[:, :st.count].sum(axis=1)
        change = (lay - 20.0 * np.array(fractions)).sum(axis=0) * DX * DX
        err = np.abs(change - r['got'] + r['lost']).max() / r['moved']
        rose = abs((z - top).sum() * DX * DX - change.sum()) / r['moved']
        check(err < 1e-9 and rose < 1e-9 and lay.min() >= 0,
              f'sediments {fractions}, 1 year in {r["steps"]} sub-steps: '
              f'balance error of a sediment {err:.1e}, of the surface '
              f'{rose:.1e} of the volume moved')


def loops():
    # four cells pass 20 m of sand round; each holds 5 m
    nx, ny = 4, 4
    s = strata(np.zeros((nx, ny)), (0.0, 1.0, 0.0),
               basement=np.array([0.0, 0.0, 1.0]))  # rock that stays
    s._needs_layer()
    fx, fy = np.zeros((nx + 1, ny)), np.zeros((nx, ny + 1))
    fx[2, 1], fy[2, 2], fx[2, 2], fy[1, 2] = 20.0, 20.0, -20.0, -20.0
    bulk = np.array([0.0, 1.0, 0.0])
    n = s.ncol
    mix, share = np.zeros((n, 3)), np.zeros((n, 3))
    mixed = np.zeros(n, np.bool_)
    rise, part = np.zeros((nx, ny)), np.ones((nx, ny))
    got, lost = np.zeros(3), np.zeros(3)
    answer, turn = np.zeros((nx, ny, 3)), np.zeros((n, 3))
    before = s.store.sum()
    for commit in (False, True):
        W._carry(W._order(fx, fy), fx, fy, bulk, s.store, s.count, s.basement,
                 np.full(n, 0.1), mix, mixed, share, rise, got, lost, part,
                 part.copy(), answer, turn, commit)
    check(np.abs(rise).max() < 1e-8, 'a loop of 20 m between cells that hold '
          f'5 m of sand: the bed changed at most {np.abs(rise).max():.1e} m')
    left = s.store.sum() + mix.sum() - before
    check(abs(left) < 1e-4 and min(mix.min(), s.store.min()) >= 0.0,
          f'sand gained {left:.1e} m of {before:.0f} m (layers in single '
          'precision)')
    same_passes()


def same_passes():
    """The passes round the loops that leave out the cells where nothing
    alters against passes of all cells, on flows with many loops"""
    nx, ny, ns = 30, 25, 3
    most, solves, cells, late_cells = 0.0, 0.0, 0, 0
    for seed in range(4):
        g = np.random.default_rng(seed)
        psi = np.cumsum(g.normal(size=(nx + 1, ny + 1)), 0) * 0.1
        fx, fy = np.diff(psi, axis=1), -np.diff(psi, axis=0)
        fx *= g.random(fx.shape) < 0.9  # else each cell passes all on
        fy *= g.random(fy.shape) < 0.9
        n = nx * ny
        store = g.random((n, 4, ns)) * (g.random((n, 4, 1)) < 0.6)
        rock = g.dirichlet(np.ones(ns), n) * (g.random((n, 1)) < 0.8)
        bulk, depth = np.array([0.0, 1.6, 1.7]), np.ones(n)
        given = g.random((n, ns)) * bulk * 0.1
        order = W._order(fx, fy)

        def run(commit, round_):
            """One call from the bed at the start"""
            rise, late = np.zeros((nx, ny)), np.zeros((n, ns))
            args = (order, fx, fy, bulk, store.copy(), 4, rock, depth,
                    np.zeros((n, ns)), np.zeros(n, np.bool_),
                    np.zeros((n, ns)), rise, np.zeros(ns), np.zeros(ns))
            sent, come = np.ones((nx, ny)), np.ones((nx, ny))
            answer = np.zeros((nx, ny, 3))
            if commit:
                W._pass(*args, sent, come, round_, late, given)
            else:
                W._carry(*args, sent, come, answer, round_, False, given)
            return rise, late, come, answer

        turn = np.zeros((n, ns))
        rise, _, come, answer = run(False, turn)
        full = np.zeros((n, ns))
        for _ in range(W.MOST_ROUNDS):
            other, late, _, _ = run(True, full)
            if np.abs(late - full).max() <= W.ROUND:
                break
            full = late
        most = max(most, np.abs(rise - other).max(),
                   np.abs(turn - full).max())
        late_cells += int((full > 0).any(axis=1).sum())
        place = np.zeros((nx, ny), np.int64)
        place[order // ny, order % ny] = np.arange(n)
        some, reach = W._round_cells(order, place, fx, fy)
        dx, dy = g.normal(size=fx.shape), g.normal(size=fy.shape)
        out = [np.zeros((nx, ny)) for _ in range(2)]
        for v, which in zip(out, ((some, reach),
                                  (order, np.ones((nx, ny), np.bool_)))):
            W._follow(order, place, *which, fx, fy, dx, dy, come, answer,
                      np.zeros((nx, ny)), v)
        solves = max(solves, np.abs(out[0] - out[1]).max())
        cells += some.size
    check(most == 0.0 and late_cells > 100, 'passes of the cells that alter '
          f'against passes of all cells, sand after its turn in {late_cells} '
          f'cells: beds differ by {most:.1e} m')
    check(solves == 0.0 and 0 < cells < 4 * n, f'derivatives round the loops '
          f'for {cells} of {4 * n} cells against all: they differ by '
          f'{solves:.1e}')


# 17 ------------------------------------------------------------------------

def fed_beach(inflow, years, ny=120, theta=10.0):
    """The beach of sand_beach() with inflow over the south edge, where the
    drift comes from: change of the bed (m), balance error over what moved,
    the result"""
    top = beach(ny=ny)
    st = strata(top, [0.0, 1.0, 0.0], cover=20.0,
                basement=np.array([0.0, 0.0, 1.0]))  # rock that stays
    z = top.copy()
    fields = waves_at(top, theta, 2.0)
    cfg = settings(inflow=['none', 'none', inflow, 'none'])
    r = W.move_by_longshore(z, st, DX, 0.0, years * 1e-3, 0.0,
                            lambda s: fields, cfg, DIAMETERS)
    lay = st.store[:, :st.count].sum(axis=1)
    change = (lay - np.array([0.0, 20.0, 0.0])).sum(axis=0) * DX * DX
    err = np.abs(change - r['got'] + r['lost']).max() / r['moved']
    return z - top, err, r


def edges():
    check(RunConfig().wave_currents.inflow == ['none'] * 4,
          'by default nothing comes in over an edge')
    drift = hand_q(2.0, 10.0) / (1.0 - 0.4)  # m3/s with pores
    runs = {}
    for name, inflow, years in (
            ('none', 'none', 0.5),
            ('half', np.array([0.0, 0.5 * drift, 0.0]), 0.5),
            ('all', np.array([0.0, drift, 0.0]), 0.5),
            ('twice', np.array([0.0, 2.0 * drift, 0.0]), 0.5),
            ('continues', 'continues', 0.5)):
        dz, err, r = runs[name] = fed_beach(inflow, years)
        note(f'{name}: {r["steps"]} sub-steps, in {r["got"].sum():.6g} m3, '
             f'out {r["lost"].sum():.6g} m3, bed {dz.sum() * DX * DX:.4g} '
             f'm3, first rows {dz[:, :10].min():.2f} to '
             f'{dz[:, :10].max():.2f} m')
        check(err < 1e-9, f'{name}: balance error {err:.1e} of the volume '
              'moved')
    seconds = 0.5e-3 * W.SECONDS_PER_KA
    dz, _, r = runs['none']
    check(r['got'].sum() == 0.0 and r['came'].sum() == 0.0,
          'none: no sand came in')
    want = drift * seconds
    check(abs(-dz.sum() * DX * DX / want - 1.0) < 0.05,
          f'none: the beach lost {-dz.sum() * DX * DX / want:.3f} of the '
          'drift that leaves it')

    def reach(d):
        """Mean distance from the edge (m) of what was worn"""
        v = -d.sum(axis=0)
        return float((v * (np.arange(v.size) + 0.5)).sum() / v.sum()) * DX

    # at a small angle, where the theory is linear
    ratio = reach(fed_beach('none', 0.4, theta=3.0)[0]) / \
        reach(fed_beach('none', 0.1, theta=3.0)[0])
    check(1.8 < ratio < 2.2, 'none: in 4 times the time the wear reaches '
          f'{ratio:.2f} times as far (2 by Pelnard-Considere 1956)')
    for name, share in (('half', 0.5), ('all', 1.0), ('twice', 2.0)):
        dz, _, r = runs[name]
        check(abs(r['got'].sum() / (share * want) - 1.0) < 1e-6 and
              r['kept'].sum() == 0.0 and
              abs(r['supplied'][2] / r['got'].sum() - 1.0) < 1e-6,
              f'{name}: all the supply came in, no more')
    worn = [runs[k][0].sum() for k in ('none', 'half', 'all', 'twice')]
    check(worn[0] < worn[1] < worn[2] < worn[3] and worn[3] > 0 and
          abs(worn[2]) < 0.1 * abs(worn[0]), 'more supply, more beach; the '
          f'drift as supply keeps it: {worn[2] / worn[0]:.3f} of the loss '
          'without supply')
    # a coast whose drift turns round at its edges: outflow does not become
    # inflow within a sub-step
    cfg = headland_cfg()
    cfg.wave_currents.inflow = ['none'] * 4
    r = drift_run(cfg, years=5.0, fractions=(0.0, 1.0, 0.0))[3]
    out = leak()
    check(r['got'].sum() == 0.0 and r['lost'].sum() > 0.0 and out == 0.0,
          f'none, round a headland: {r["got"].sum():g} m3 in, '
          f'{r["lost"].sum():.3g} m3 out; at an outflow that ends in a '
          f'sub-step {out:g} in')
    supply_runs()


def leak():
    """What Drift.step() lets in (m2/s) over an edge with "none" on a rough
    bed for ever longer sub-steps"""
    top = beach() + np.random.default_rng(2).normal(0.0, 0.5, (60, 20))
    cfg = settings(inflow=['none'] * 4)
    d = W.Drift(top.shape, DX, cfg, (False,) * 4, (False,) * 4)
    d.set_waves(waves_at(top, 25.0, 2.0))
    d.start(top, 0.0)
    full = np.ones(top.shape)
    d.fluxes(top, 0.0, full)
    worst = 0.0
    for dt in 10.0 ** np.arange(4, 10):
        q = d.step(dt, full, full)
        if q is not None:
            worst = max(worst, float(W._enters(*q).max()))
    return worst


def supply_runs():
    """Runs of the program: the log, the sources, the refused settings"""
    key = '[wave_currents]\n'
    given = 'south_inflow = [0, 0.02, 0]\n'
    named = '[provenance]\nedge_inflow = "coast"\n'
    dry = RUN[:RUN.index('[[channel]]')] + RUN[RUN.index('[[wave]]'):]
    with tempfile.TemporaryDirectory(prefix='long_') as d:
        def go(name, more, change=lambda s: s, text=dry):
            run = os.path.join(d, f'{name}.toml')
            out = os.path.join(d, f'{name}.gridb')
            with open(run, 'w') as f:
                f.write(change(text.format(out=out)).replace(
                    key, key + more).replace('[checkpoint]',
                                             named + '[checkpoint]'
                                             if 'named' in name else
                                             '[checkpoint]'))
            code, log = _cli([run])
            return code, log, out

        def line(log, text):
            return next((x.strip() for x in log.splitlines() if text in x),
                        '')

        def number(log, text, after):
            words = line(log, text).split(after)
            return float(words[1].split()[0].strip(',')) if len(words) > 1 \
                else math.nan

        want = 0.02 * 0.008 * W.SECONDS_PER_KA * 1e-9  # km3 in 8 years
        code, log, plain = go('plain', given)
        got = number(log, 'given supply that came in', 'south ')
        check(code == 0 and abs(got / want - 1.0) < 1e-5,
              f'a run: {got:.6g} km3 of the {want:.6g} km3 given came in')
        table = [x.split() for x in log.splitlines()
                 if x.startswith('  wave currents  ')]
        check(bool(table) and abs(float(table[-1][3]) - want) < 1e-6,
              'and stands under "in" of the balance of the run')
        code, log, out = go('named', given)
        a, b = read_result(plain).layers, read_result(out).layers
        coast = line(go('named_river', given, text=RUN)[1],
                     '  coast ').split()
        check(code == 0 and len(coast) == 3 and 0 < float(coast[1]) < want,
              'with [provenance]: a source of its own, of which '
              f'{coast[1] if coast else 0} km3 is left in the deposit')
        big = max(np.abs(x.surface - y.surface).max() for x, y in zip(a, b))
        check(big < 1e-9, f'and the same surface within {big:.1e} m')
        code, log, _ = go('curve', given + 'south_inflow_curve = '
                          '[[0, 0], [0.008, 1]]\n')
        half = number(log, 'given supply that came in', 'south ')
        check(code == 0 and abs(half / want - 0.5) < 1e-5,
              'south_inflow_curve from 0 to 1: half of it')
        code, log, _ = go('still', 'transport_coefficient = 0\n' + given)
        kept = number(log, 'did not come in', 'south ')
        check(code == 0 and abs(kept / want - 1.0) < 1e-5,
              'without a drift nothing comes in, and the log warns')
        closed = '[wave_fronts]\ntransport = "shoreface"\n' \
            'south_edge = "closed"\n' + key
        for name, more, text, change in (
                ('mud', 'south_inflow = [0, 0.02, 0.01]\n', 'sand only',
                 None),
                ('few', 'south_inflow = [0.02]\n', 'one value per', None),
                ('minus', 'south_inflow = [0, -1, 0]\n', '0 or more', None),
                ('word', 'south_inflow = "open"\n', '"continues"', None),
                ('curve', 'south_inflow_curve = [[0, 1]]\n', 'needs', None),
                ('closed', given, 'closes', lambda s: s.replace(key, closed))
        ):
            code, log, _ = go('bad', more, change or (lambda s: s))
            check(code != 0 and text in log, f'refused: {name}' + (
                '' if code != 0 and text in log else ': ' + log[-300:]))


TESTS = [('Current at the breaker line', breaker_current),
         ('Profile across the shore', profiles),
         ('Waves head on', normal_incidence),
         ('CERC drift on a straight beach', straight_beach),
         ('Uniform beach', uniform_beach),
         ('Mass balance', mass_balance),
         ('Spit downdrift of a headland', spit),
         ('Sub-steps and smoothing', refinement),
         ('Same run, restart, numba', repeat),
         ('Old keys', old_keys),
         ('Uniform beach of sand', uniform_sand),
         ('Beach oblique to the grid', oblique_beach),
         ('A bend of the shore spreads', spreading),
         ('Smaller sub-steps', converging),
         ('Mass of each sediment, long sub-steps', conserving),
         ('Sand in loops of the flow', loops),
         ('What comes in over the edges', edges)]


def main():
    p = argparse.ArgumentParser(description='Benchmarks of the longshore '
                                'currents')
    p.add_argument('--no-numba', action='store_true')
    p.add_argument('--only', default='')
    p.add_argument('--bend', help=argparse.SUPPRESS)
    a = p.parse_args()
    if a.bend:
        np.save(a.bend, bend())
        return 0
    print(f'{"with" if HAVE_NUMBA else "without"} numba')
    only = [int(x) for x in a.only.split(',') if x]
    for k, (name, fn) in enumerate(TESTS, 1):
        if not only or k in only:
            print(f'{k}. {name}')
            t0 = time.time()
            fn()
            print(f'     ({time.time() - t0:.1f} s)')
    print(f'\n{failures} failure(s)' if failures else '\nAll passed')
    return 1 if failures else 0


if __name__ == '__main__':
    sys.exit(main())
