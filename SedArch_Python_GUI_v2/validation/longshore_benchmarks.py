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
    without numba: the same surface and sediments.
10. The old keys factor, sed_factor and max_depth are refused.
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
        for name, numba in (('a', True), ('b', True), ('c', False)):
            out = os.path.join(d, f'{name}.gridb')
            run = os.path.join(d, f'{name}.toml')
            with open(run, 'w') as f:
                f.write(RUN.format(out=out))
            code, log = _cli([run], numba)
            if code:
                check(False, log[-800:])
                return
            got[name] = out
            if name == 'a':
                for line in log.splitlines():
                    if 'wave currents carried' in line:
                        note(line.strip())
        check(_sha(got['a']) == _sha(got['b']), 'the same run twice: the '
              'same bytes')
        check(_same_bed(got['a'], got['c']), 'with and without numba: the '
              'same surface and sediments, the currents within 1e-12 m/s'
              if HAVE_NUMBA else 'numba is not installed')
        whole = _sha(got['a'])
        code, log = _cli(['--restart', os.path.join(d, 'a_2.ckpt'),
                          os.path.join(d, 'a.toml')])
        check(code == 0 and _sha(got['a']) == whole,
              'restart after step 2 of 4: the same bytes' +
              ('' if code == 0 else ': ' + log[-500:]))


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


TESTS = [('Current at the breaker line', breaker_current),
         ('Profile across the shore', profiles),
         ('Waves head on', normal_incidence),
         ('CERC drift on a straight beach', straight_beach),
         ('Uniform beach', uniform_beach),
         ('Mass balance', mass_balance),
         ('Spit downdrift of a headland', spit),
         ('Sub-steps and smoothing', refinement),
         ('Same run, restart, numba', repeat),
         ('Old keys', old_keys)]


def main():
    p = argparse.ArgumentParser(description='Benchmarks of the longshore '
                                'currents')
    p.add_argument('--no-numba', action='store_true')
    p.add_argument('--only', default='')
    a = p.parse_args()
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
