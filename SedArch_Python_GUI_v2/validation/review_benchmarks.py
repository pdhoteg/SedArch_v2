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
"""Tests of how processes and settings work together.

  python3 validation/review_benchmarks.py [--only N,N]

 1. [provenance] with carbonate producers, their lime mud and factories:
    the SED maps are those of the run without it, and the carbonate is of
    the source 'growth'; soil keeps the source of what is altered.
 2. [provenance] with high-energy events: the SED maps are those of the run
    without it.
 3. Stream power and river detachment over rock of erodibility 0 under a
    thin film: the film goes, the rock stays.
 4. Longshore drift over sandy rock: an open up-drift edge of a uniform
    beach is worn no deeper than the middle.
 5. A turbidity current takes a new path when the bed was changed between
    steps.
 6. With lateral motion the basement under [[bedrock_unit]] moves with the
    columns, and the KARST, PELAGIC and SLOPE_FAILURE maps with them.
 7. A continued run has the net-to-gross of the unbroken run, a NET_BODY
    map for every layer, and the event clock of turbidity currents goes on.
 8. Shoreface waves say that rock_wear and roughness do not act on them.
 9. Turbidity currents and high-energy events take no rock of erodibility 0:
    the deposits go, the rock stays, and no sediment is made or lost.
10. Where a step cuts through the deposits, they are cut first and the rock
    then at its own rate for the time left, for weaker and stronger rock;
    the result goes to the exact one as the steps shrink.
11. Fines of the sheet flow stop at sea level; each sediment is kept, and
    what finds no room is counted.
12. A wave group with sed_factor 0 wears no rock.
13. The new kernels give the same numbers with and without numba.
14. Without stream power the log says what the erodibility of a bedrock unit
    does: 0 keeps rivers out of the rock, other values have no effect, and
    with no river, turbidity current or coastal event only the fractions act.
"""

from __future__ import annotations

import argparse
import io
import os
import re
import subprocess
import sys
import tempfile
from types import SimpleNamespace

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from sedarch.core.strata import Strata  # noqa: E402
from sedarch.io.records import read_records  # noqa: E402
from sedarch.numerics import REAL  # noqa: E402
from turbidity_case import canyon_run  # noqa: E402

failures = 0


def check(ok, text):
    global failures
    failures += not ok
    print(f'  {"ok  " if ok else "FAIL"}   {text}')


def example(name):
    with open(os.path.join(ROOT, 'examples', name, 'run.toml')) as f:
        return f.read()


def run(tmp, tag, text, *settings):
    """Run the run file text; returns (layers: a dict of maps for each TIME,
    maps after the last TIME included, log)"""
    out = os.path.join(tmp, tag, 'result.gridb')
    os.makedirs(os.path.dirname(out), exist_ok=True)
    text = re.sub(r'(?m)^output = .*$', f'output = "{out}"', text, count=1)
    path = os.path.join(tmp, tag, 'run.toml')
    with open(path, 'w') as f:
        f.write(text)
    args = [sys.executable, '-m', 'sedarch']
    for s in settings:
        args += ['--set', s]
    p = subprocess.run(args + [path], cwd=ROOT, capture_output=True,
                       text=True)
    log = p.stdout + p.stderr
    if p.returncode or 'Run completed normally' not in log:
        check(False, f'{tag}: the run failed: ' + log[-600:])
        return None, log
    layers = []
    for r in read_records(out):
        if r.keyword == 'TIME':
            layers.append({})
        elif layers and r.has_numbers:
            layers[-1][r.keyword] = np.array(r.value)
    return layers, log


def sed_difference(a, b):
    """Largest difference of the SED maps of all layers"""
    worst = 0.0
    for x, y in zip(a, b):
        for k in x:
            if re.fullmatch(r'SED\d+', k):
                worst = max(worst, float(np.abs(x[k] - y[k]).max()))
    return worst


def with_provenance(tmp, tag, name, *settings, made=True, extra='', prov=''):
    text = example(name)
    a, _ = run(tmp, tag + '_plain', text, *settings)
    b, log = run(tmp, tag + '_prov',
                 text + extra + '\n[provenance]\nbasement = "rock"\n' + prov, *settings)
    if a is None or b is None:
        return
    d = sed_difference(a, b)
    check(d < 2e-3, f'{name}: SED maps with and without [provenance] '
                    f'differ by at most {d:.2g}')
    if made:
        part = max(float(m.get('PROV_GROWTH', np.zeros(1)).max())
                   for m in b)
        check(part > 0, f'{name}: source growth holds up to {part:.2g} of '
                        'a layer')


def test_1(tmp):
    for name in ('78_producer_community_ramp', '92_light_factory_mosaic',
                 '104_mixed_shelf_lagoon'):
        with_provenance(tmp, name[:3], name, 'time.step_count=3')

    from sedarch.carbonatePlatform.environment import alter_to_soil
    # one column, classes (clay, carbonate, soil) x 2 sources
    store = np.zeros((1, 1, 6), REAL)
    store[0, 0, 2], store[0, 0, 3] = 0.3, 0.1  # carbonate of each source
    carb = np.array([0, 0, 1, 1, 0, 0], np.bool_)
    try:
        alter_to_soil(store, 1, carb, 4, np.array([True]), 0.2, 1.0, 2)
    except TypeError as e:
        check(False, f'soil with sources: {e}')
        return
    check(np.allclose(store[0, 0], [0, 0, 0.15, 0.05, 0.15, 0.05]),
          f'soil keeps the source: {np.round(store[0, 0], 3).tolist()}')


def test_2(tmp):
    # a second source: a unit of the same rock under the whole grid
    unit = ('\n[[bedrock_unit]]\nbase = -10000.0\nerodibility = 1.0\n'
            'fractions = [0.15, 0.4, 0.3, 0.15]\n')
    with_provenance(tmp, 't2', '62_tsunami_sand_sheet', made=False,
                    extra=unit, prov='bedrock_unit = "deep"\n')


def test_3(tmp):
    from sedarch.processes.sheet_flow import move_by_overland_flow
    from sedarch.landformDynamics import laws, rivers as rv

    nx, ny = 20, 3
    top = np.zeros((nx, ny), REAL)
    top[:] = (np.arange(nx, 0, -1) * 5.0)[:, None]
    strata = Strata(nx, ny, [0.5, 0.5])
    strata.open_layer()
    film = 0.001
    strata.lay(np.full((nx, ny, 2), film / 2, REAL))
    start = top.copy()
    src = np.zeros((nx, ny), REAL)
    src[0, :] = 50
    law = SimpleNamespace(k=1e-3, m=0.5, n=1.0, sed_k=1.0)
    move_by_overland_flow(top, strata, 100.0, 0.0, 10.0, -100.0, [0.2, 0.05],
                          src, 1.0, 100.0, [1.0, 1.0], 0.5, law,
                          np.zeros((nx, ny), REAL))
    # what the rock lost: the fall of the surface beyond the loss of cover
    cover = strata.thickness()
    rock = (start - top) - (film - cover)
    check(float(rock.max()) < 1e-4,
          f'stream power: rock of erodibility 0 lowered by at most '
          f'{float(rock.max()):.3g} m under a {film:g} m film')

    n = 10
    st = Strata(n, 1, [1.0])
    st.open_layer()
    st.lay(np.full((n, 1, 1), film, REAL))
    z = np.arange(n, dtype=np.float64) * 10.0
    order = np.arange(n)
    rcv = order - 1
    rcv[0] = -1
    dist = np.full(n, 100.0)
    ghost = np.zeros(n)
    q = np.ones(n)
    rock = np.zeros(n)
    fac = np.ones(n)
    laws.rock_factor(st.store, st.count, rock, 1.0, 0.0, fac)
    e = np.zeros(n)
    args = [order, rcv, dist, ghost, q, z.copy(), z, -1.0, 1e-3 * fac, 0.5,
            1.0, 1000.0, 0, n, 1, e]
    cover = np.full(n, film)
    if hasattr(laws, 'cover_depth'):
        laws.cover_depth(st.store, st.count, cover)
    args += [cover, 1e-3 * rock]
    rv.incise(*args)
    check(float(e.max()) <= film * 1.001,
          f'river detachment: incision at most {float(e.max()):.3g} m, the '
          f'film is {film:g} m')


def test_4(tmp):
    import longshore_benchmarks as lb

    top = lb.beach(ny=30)
    # sandy rock with no deposit on it
    st = lb.strata(top, [0.0, 0.0, 0.0], cover=0.0,
                   basement=np.array([0.0, 1.0, 0.0]))
    z = top.copy()

    def waves(surface):
        return lb.waves_at(surface, 25.0, 2.0)

    lb.W.move_by_longshore(z, st, lb.DX, 0.0, 0.01, 0.0, waves,
                           lb.settings(), lb.DIAMETERS)
    change = z - top
    ny = change.shape[1]
    up = float(change[:, 0].min())  # the drift goes to +y
    middle = float(change[:, ny // 2].min())
    check(min(up, middle) > -0.01,
          f'uniform beach: the up-drift edge lowered by {-up:.3g} m, the '
          f'middle by {-middle:.3g} m')


def test_5(tmp):
    from sedarch.config import read_run
    from sedarch.model.processes import TurbidityCurrents
    from sedarch.model.start import initial_state
    from sedarch.processes.base import StepTime

    text = canyon_run(tmp)
    # little sediment, so the current's own deposit keeps its path
    text = text.replace('[4000, 5000, 3000, 0, 6, 3]',
                        '[4000, 5000, 3000, 0, 0.006, 0.003]')
    out = os.path.join(tmp, 't5.gridb')
    text = re.sub(r'(?m)^output = .*$', f'output = "{out}"', text, count=1)
    path = os.path.join(tmp, 't5.toml')
    with open(path, 'w') as f:
        f.write(text)
    log = io.StringIO()
    cwd = os.getcwd()
    os.chdir(ROOT)
    try:
        cfg = read_run(path)
        s = initial_state(cfg, log)
    finally:
        os.chdir(cwd)
    s.strata.open_layer()
    p = TurbidityCurrents(cfg, s, log)
    assert p.run(StepTime(0, 0.0, 0.5, 0.5), s)
    sr = next(iter(p.runs.values()))
    p.run(StepTime(1, 0.5, 0.5, 1.0), s)
    old = list(sr.path) or None
    check(old is not None and len(old) > 6, 'a path is kept between steps')
    if old is None:
        return
    paths = sr.paths
    p.run(StepTime(2, 1.0, 0.5, 1.5), s)
    check(sr.paths == paths, f'the path is kept over a bed nothing else '
                             f'changed ({paths} then {sr.paths} paths)')
    nx = s.top.shape[0]
    c = sr.path[len(sr.path) // 3]  # a ridge raised across the path
    iy, ix = c // nx, c % nx
    s.top[max(ix - 1, 0):ix + 2, max(iy - 3, 0):iy + 4] += REAL(60.0)
    paths = sr.paths
    p.run(StepTime(3, 1.5, 0.5, 2.0), s)
    check(sr.paths > paths, f'a new path after the bed was changed '
                            f'({paths} then {sr.paths} paths)')


def test_6(tmp):
    from sedarch.model.simulation import Simulation
    from sedarch.processes.bedrock import BedrockUnits

    nx, ny = 4, 3
    f = np.zeros((nx, ny, 2))
    f[:, :, 0] = np.arange(nx)[:, None] / 3.0
    f[:, :, 1] = 1.0 - f[:, :, 0]
    strata = Strata(nx, ny, f)
    unit = SimpleNamespace(base_map=None, base=-1000.0, erodibility=1.0,
                           fractions=np.zeros(0))
    b = BedrockUnits()
    b.setup([unit], strata)
    # every column takes its western neighbour
    src = np.array([iy * nx + max(ix - 1, 0) for iy in range(ny)
                    for ix in range(nx)])
    top = np.zeros((nx, ny), REAL)
    state = SimpleNamespace(
        strata=strata, top=top, cellside=100.0,
        cement=np.zeros((0, 0), REAL), exposure=np.zeros((0, 0), REAL))
    for name in ('karst', 'pelagic', 'slope_failure'):
        g = np.zeros((nx, ny), REAL)
        g[1, :] = 1
        setattr(state, name, g)
    empty = np.zeros((0, 0), REAL)
    row = SimpleNamespace(used=False, raised=0.0, lowered=0.0)
    stub = SimpleNamespace(
        state=state, budget=[row], lateral_row=0, balance=None,
        step_change=empty, exhumation=empty, bs_water=[], bedrock=True,
        bedrock_units=b, facies=None, transport=[],
        env_classes=SimpleNamespace(on=False),
        cfg=SimpleNamespace(facies=[]),
        horizons=SimpleNamespace(move=lambda *a: None))
    from sedarch.model import simulation as sim
    keep = sim.move_with_columns

    def moved(g, s, told, record):
        g[...] = g.ravel(order='F')[s].reshape(g.shape, order='F')

    sim.move_with_columns = moved
    try:
        Simulation.move_columns(stub, src, None)
    finally:
        sim.move_with_columns = keep
    b.update(state.top, empty, strata)
    got = strata.as_map(strata.basement)[:, 0, 0]
    check(np.allclose(got, [0, 0, 1 / 3, 2 / 3]),
          f'basement after the move: {np.round(got, 3).tolist()}')
    for name in ('karst', 'pelagic', 'slope_failure'):
        row = getattr(state, name)[:, 0].tolist()
        check(row == [0, 0, 1, 0], f'{name} map moved: {row}')


def continued(text, result):
    """The run file continuing result: no grid, bathymetry or sediments"""
    for t in ('grid', 'bathymetry', 'sediments'):
        text = re.sub(rf'(?ms)^\[{t}\]\n.*?(?=^\[)', '', text)
    text = re.sub(r'(?m)^start = .*\n', '', text)
    text = re.sub(r'(?m)^sealevel = .*\n', '', text)
    return re.sub(r'(?m)^(output = .*)$',
                  rf'\1\ncontinue_from = "{result}"', text, count=1)


def test_7(tmp):
    text = example('54_shoreface_facies_cycles')
    whole, _ = run(tmp, 't7_whole', text, 'time.step_count=4')
    run(tmp, 't7_first', text, 'time.step_count=2')
    cont = continued(text, os.path.join(tmp, 't7_first', 'result.gridb'))
    second, _ = run(tmp, 't7_second', cont, 'time.step_count=2')
    if whole is None or second is None:
        return
    # the two runs differ a little from the step after the restart (without
    # [[facies]] too), so the earlier layers themselves are compared
    have = [k for k, m in enumerate(second) if k and 'FACIES' in m]
    same = [k for k in have if k <= 2 and
            np.array_equal(second[k]['FACIES'], whole[k]['FACIES'])]
    check(have == [1, 2, 3, 4] and same == [1, 2],
          f'continued result: FACIES in layers {have}, as unbroken in {same}')
    body = next(m['NET_BODY'] for m in reversed(second) if 'NET_BODY' in m)
    n = 1 if body.ndim == 2 else body.shape[2]
    check(n == 4, f'NET_BODY has {n} map(s) for 4 layers')
    net = [float(r[-1]['NET_THICKNESS'].mean()) for r in (whole, second)]
    check(abs(net[1] - net[0]) < 0.2 * net[0],
          f'net thickness, unbroken and continued: {net[0]:.3g} and '
          f'{net[1]:.3g} m')

    text = canyon_run(tmp)
    text = text.replace('event_period = 0.5', 'event_period = 1.5')

    def events(log):
        return float(re.search(r'([\d.]+) events', log).group(1))

    _, whole = run(tmp, 't7_t_whole', text, 'time.step_count=4')
    _, one = run(tmp, 't7_t_first', text, 'time.step_count=2')
    cont = continued(text, os.path.join(tmp, 't7_t_first', 'result.gridb'))
    _, two = run(tmp, 't7_t_second', cont, 'time.step_count=2')
    check(events(one) + events(two) == events(whole),
          f'turbidity events: {events(one):g} + {events(two):g}, unbroken '
          f'{events(whole):g}')


def test_8(tmp):
    text = example('91_fuzzy_carbonate_platform')
    text = re.sub(r'(?m)^\[sediments\]\n', '[sediments]\nrock_wear = 0.1\n',
                  text)
    _, log = run(tmp, 't8', text, 'time.step_count=1')
    check('rock_wear act' in log, 'a warning names rock_wear')


def hard_run(tmp, tag, name, fractions, *settings):
    unit = ('\n[[bedrock_unit]]\nbase = -10000.0\nerodibility = 0.0\n'
            f'fractions = {fractions}\n')
    return run(tmp, tag, example(name) + unit, *settings)


def loaded(tmp, tag, text, settings_text=''):
    """(cfg, state) of the run file text, not run"""
    from sedarch.config import read_run
    from sedarch.model.start import initial_state

    text = re.sub(r'(?m)^output = .*$',
                  f'output = "{os.path.join(tmp, tag + ".gridb")}"',
                  text, count=1)
    if settings_text:
        text = text.replace('[highEnergyEvents]\n',
                            '[highEnergyEvents]\n' + settings_text)
    path = os.path.join(tmp, tag + '.toml')
    with open(path, 'w') as f:
        f.write(text)
    cwd = os.getcwd()
    os.chdir(ROOT)
    try:
        cfg = read_run(path)
        s = initial_state(cfg, io.StringIO())
    finally:
        os.chdir(cwd)
    return cfg, s


def test_9(tmp):
    from sedarch.highEnergyEvents.coastal import CoastalEvents
    from sedarch.highEnergyEvents import wave1d
    from sedarch.processes.base import StepTime

    from sedarch.model.processes import TurbidityCurrents

    # turbidity currents over a thin cover on hard rock, bare in part
    cfg, s = loaded(tmp, 't9_t', canyon_run(tmp))
    nx, ny = s.top.shape
    load = np.zeros((nx, ny, 3), REAL)
    load[:] = np.array([0.0, 0.3, 0.7]) * 0.5
    load[::2] = 0
    s.strata.open_layer()
    s.strata.lay(load)
    s.top += load.sum(axis=2)
    s.strata.hard = np.ones(nx * ny, np.bool_)
    rock = s.top - s.strata.thickness()
    before = s.strata.inventory().astype(np.float64) * s.cellside ** 2
    p = TurbidityCurrents(cfg, s, io.StringIO())
    for i in range(3):
        assert p.run(StepTime(i, 0.5 * i, 0.5, 0.5 * (i + 1)), s)
    fall = float((rock - (s.top - s.strata.thickness())).max())
    check(fall < 1e-3, f'turbidity currents: rock of erodibility 0 lowered '
                       f'by at most {fall:.2g} m')
    supplied, lost, _ = p.counts()
    after = s.strata.inventory().astype(np.float64) * s.cellside ** 2
    off = np.abs(after - before - supplied + lost)[1:] / supplied[1:]
    check(off.max() < 1e-4, f'turbidity currents: each sediment kept to '
                            f'{off.max():.1g} of its supply')

    # the run itself marks the rock: events over bare hard rock
    layers, _ = hard_run(tmp, 't9_c', '62_tsunami_sand_sheet',
                         [0.15, 0.4, 0.3, 0.15], 'time.step_count=2')
    if layers is not None:
        got = max(float(m[k].max()) for m in layers[1:]
                  for k in ('HEE_EROSION', 'HEE_DEPOSIT') if k in m)
        check(got == 0, f'events over bare rock of erodibility 0: at most '
                        f'{got:.3g} m taken or laid')

    # a thin cover on part of the rock: it may move, the rock stays
    for tag, extra in (('shoreface', ''), ('land', 'land_erosion = true\n'),
                       ('wave', 'flow_surface = "wave"\n')):
        cfg, s = loaded(tmp, 't9_' + tag,
                        example('62_tsunami_sand_sheet'), extra)
        nx, ny = s.top.shape
        s.writer = SimpleNamespace(write=lambda r: None)
        load = np.zeros((nx, ny, 4), REAL)
        load[:] = np.array([0.15, 0.4, 0.3, 0.15]) * 0.004
        load[::2] = 0  # bare rock between
        s.strata.open_layer()
        s.strata.lay(load)
        s.top += load.sum(axis=2)
        s.strata.hard = np.ones(nx * ny, np.bool_)
        rock = s.top - s.strata.thickness()
        before = s.strata.inventory().astype(np.float64).copy()
        ok = CoastalEvents(cfg, io.StringIO()).run(
            StepTime(0, 0.0, 1.0, 1.0), s)
        fall = float((rock - (s.top - s.strata.thickness())).max())
        after = s.strata.inventory().astype(np.float64)
        check(ok and fall < 1e-6,
              f'events ({tag}): rock lowered by at most {fall:.2g} m')
        total = after.sum() / before.sum() - 1
        each = float(np.abs(after - before).max() / before.sum())
        if tag == 'wave':  # what the wave loses to the deeper sea is gone
            check(total < 1e-6, f'events ({tag}): no sediment made '
                                f'(total changed by {total:+.2g})')
        else:
            check(each < 1e-6, f'events ({tag}): each sediment kept '
                               f'(largest change {each:.2g} of the whole)')

    # a bin of the wave profile with cells on hard rock and on other rock
    st = Strata(3, 1, [1.0])
    st.open_layer()
    st.lay(np.array([0.1, 1.0, 0.0]).reshape(3, 1, 1).astype(REAL))
    st.hard = np.array([True, False, True])
    prof = SimpleNamespace(bin=np.zeros((3, 1), np.int64))
    give = wave1d._by_cell(prof, np.array([[0.6]]), st, (3, 1))[:, 0]
    check(np.allclose(give, [0.1, 1.7, 0.0]),
          f'wave bin, 0.6 m a cell: the cells give {np.round(give, 3).tolist()}')


def cut_once(node, cover, sed_k, rock_k, parts, total=1.0, height=10.0):
    """Incision (m) of one node height m above a fixed outlet, in parts"""
    h, c = height, cover
    for _ in range(parts):
        e = node(h, c, sed_k, rock_k, total / parts)
        h, c = h - e, max(c - e, 0.0)
    return height - h


def sheet_node(h, cover, sed_k, rock_k, dt):
    from sedarch.processes.sheet_flow import _stream_incision

    e = np.zeros(2)
    _stream_incision(np.array([1, 0]), np.ones(2), np.array([0.0, h / 100.0]),
                     np.zeros(16, np.int64), np.eye(1, 16, 8)[0],
                     np.array([0, 1], np.uint8), np.array([0.0, h]),
                     np.full(2, 100.0), np.array([0.0, cover]), 100.0, 0.5,
                     1.0, sed_k, np.full(2, float(rock_k)), dt, e)
    return float(e[1])


def river_node(h, cover, sed_k, rock_k, dt):
    from sedarch.landformDynamics import rivers as rv

    e = np.zeros(2)
    rv.incise(np.array([0, 1]), np.array([-1, 0]), np.full(2, 100.0),
              np.zeros(2), np.ones(2), np.array([0.0, h]),
              np.array([0.0, h]), -1.0,
              np.full(2, 100.0 * (sed_k if cover > 0 else rock_k)), 0.5, 1.0,
              dt, 0, 2, 1, e, np.array([0.0, cover]),
              np.full(2, 100.0 * rock_k))
    return float(e[1])


def test_10(tmp):
    height, cover, sed_k = 10.0, 2.0, 1.0
    for label, node in (('stream power', sheet_node),
                        ('river detachment', river_node)):
        for rock_k, word in ((0.25, 'stronger'), (4.0, 'weaker')):
            # exact: h falls as exp(-sed_k t) to the base, then rock_k
            t0 = -np.log((height - cover) / height) / sed_k
            exact = height - (height - cover) * np.exp(-rock_k * (1 - t0))
            tau = cover / (sed_k * (height - cover))
            one = height - (height - cover) / (1 + rock_k * (1 - tau))
            got = cut_once(node, cover, sed_k, rock_k, 1)
            check(abs(got - one) < 1e-4,
                  f'{label}, {word} rock, one step: cut {got:.4f} m '
                  f'(cover then rock: {one:.4f} m)')
            err = [abs(cut_once(node, cover, sed_k, rock_k, n) - exact)
                   for n in (4, 16, 64, 256)]
            check(all(b < 0.5 * a for a, b in zip(err, err[1:])) and
                  err[-1] < 0.01,
                  f'{label}, {word} rock: error to {exact:.4f} m in 4 to '
                  '256 steps ' + ', '.join(f'{x:.2g}' for x in err))


def plume_case(sea_floor):
    """Sheet flow that brings much mud into a small basin with shores all
    round, in one increment (only the plume lays in the basin); returns
    (top, layers before and after, lost, no_room), m3"""
    import inspect

    from sedarch.processes.sheet_flow import move_by_overland_flow

    nx, ny = 21, 21
    ix, iy = np.meshgrid(np.arange(nx), np.arange(ny), indexing='ij')
    away = np.maximum(np.abs(ix - 10), np.abs(iy - 10))
    top = np.where(away <= 4, -sea_floor, 2.0 * (away - 4)).astype(REAL)
    strata = Strata(nx, ny, [0.5, 0.5])
    strata.open_layer()
    strata.lay(np.full((nx, ny, 2), 50.0, REAL))
    before = strata.inventory().astype(np.float64) * 100.0 ** 2
    src = np.zeros((nx, ny), REAL)
    src[0, :] = src[-1, :] = src[:, 0] = src[:, -1] = 50
    lost = np.zeros(2)
    full = np.zeros(2)
    more = {}
    if 'no_room' in inspect.signature(move_by_overland_flow).parameters:
        more['no_room'] = full
    move_by_overland_flow(top, strata, 100.0, 0.0, 1.0, 0.0,
                          [0.005, 0.005], src, 500.0, 300.0, [1.0, 1.0], 1.0,
                          lost_each=lost, **more)
    after = strata.inventory().astype(np.float64) * 100.0 ** 2
    return top, before, after, lost, full


def test_11(tmp):
    ix, iy = np.meshgrid(np.arange(21), np.arange(21), indexing='ij')
    basin = np.maximum(np.abs(ix - 10), np.abs(iy - 10)) <= 4
    for floor, filled in ((0.01, True), (500.0, False)):
        top, before, after, lost, full = plume_case(floor)
        high = float(top[basin].max())
        check(high < 1e-6, f'sea {floor:g} m deep: highest sea node at '
                           f'{high:+.3g} m')
        off = np.abs(before - after - lost) / before
        check(off.max() < 1e-9,
              f'sea {floor:g} m deep: each sediment kept to {off.max():.1g}')
        check((full.sum() > 0) == filled,
              f'sea {floor:g} m deep: {full.sum():.3g} m3 found no room, '
              f'{(lost - full).sum():.3g} m3 left the grid')


def test_12(tmp):
    from sedarch.processes.wave_power import wave_power

    top = np.full((6, 4), -3.0, REAL)

    def v2(*factors):
        groups = [SimpleNamespace(
            factor=1.0, sed_factor=f, time_curve=lambda t, d: 1.0,
            sources=np.array([[90.0], [1.0], [9.0]])) for f in factors]
        return float(wave_power(top, 100.0, 0.0, 0.0, groups)['v2'].max())

    one, two, none = v2(1.0), v2(1.0, 0.0), v2(0.0)
    check(one > 0 and two == one and none == 0,
          f'V^2 of rock wear: one group {one:.3g}, with a second of '
          f'sed_factor 0 {two:.3g}, that one alone {none:.3g}')


def kernels():
    top, _, after, lost, full = plume_case(0.01)
    cuts = [cut_once(node, 2.0, 1.0, k, 3)
            for node in (sheet_node, river_node) for k in (0.25, 4.0)]
    return np.r_[np.asarray(top, float).ravel(), after, lost, full, cuts]


def test_13(tmp):
    out = os.path.join(tmp, 'plain.npy')
    code = ('import sys; sys.modules["numba"] = None\n'
            'sys.path[:0] = [sys.argv[2], sys.argv[3]]\n'
            'import numpy as np, review_benchmarks as r\n'
            'from sedarch._jit import HAVE_NUMBA\n'
            'assert not HAVE_NUMBA\n'
            'np.save(sys.argv[1], r.kernels())\n')
    p = subprocess.run([sys.executable, '-c', code, out, ROOT,
                        os.path.join(ROOT, 'validation')],
                       capture_output=True, text=True)
    if p.returncode:
        check(False, 'without numba: ' + p.stderr[-600:])
        return
    d = float(np.abs(np.load(out) - kernels()).max())
    check(d < 1e-6, f'with and without numba: largest difference {d:.2g}')


def test_14(tmp):
    unit = ('\n[[bedrock_unit]]\nbase = -10000.0\nerodibility = %s\n'
            'fractions = [0.2, 0.3, 0.5]\n')
    only, leave = 'only their fractions are used', \
        '[[channel]] rivers leave rock of erodibility 0 uncut'
    other = 'any other erodibility has no effect'
    river = ('[grid]\ncellside = 100\n[bathymetry]\nfile = "%s"\n'
             '[sediments]\ndiameters = [2, 0.25, 0.02]\n'
             'base_fractions = [0.2, 0.3, 0.5]\n[time]\nstart = 0\n'
             'step_duration = 1\nstep_count = 1\nsealevel = 0\n')
    path = os.path.join(tmp, 'plane.grid')
    with open(path, 'w') as f:
        f.write('NX = 20\nNY = 9\nCELLSIDE = 100\nBATHYMETRY =\n' + (' '.join(
            f'{40 - 4 * i}' for i in range(20)) + '\n') * 9)
    text = 'output = "x"\n' + river % path
    water = ('[[channel]]\nfactor = 1\n'
             'sources = [[100, 400, 50, 0, 1e-7, 1e-7]]\n')
    wash = '[[dispersion]]\nfactor = 0.01\n'
    cut = {}
    for tag, process, e, has, lacks in (
            ('zero', water, 0, [leave], [only, other, 'WARNING: bedrock']),
            ('two', water, 2, [leave, other, 'WARNING: bedrock'], [only]),
            ('none', wash, 0, [only, 'WARNING: bedrock'], [leave, other])):
        layers, log = run(tmp, 't14' + tag, text + process + unit % e)
        check(layers is not None and all(x in log for x in has) and
              not any(x in log for x in lacks),
              f'{tag}: the log says what erodibility {e} does')
        if process is water and layers is not None:
            m = re.search(r'\(([-+0-9.e]+) km3 more taken from the basement',
                          log)
            cut[e] = float(m.group(1)) if m else 0.0
    check(cut.get(2, 0) > 0 and cut.get(0, 1) <= 1e-9 * cut.get(2, 0),
          f'and it is true: rock cut {cut.get(0)} km3 at 0, {cut.get(2)} at 2')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--only')
    args = ap.parse_args()
    tests = [v for k, v in sorted(globals().items(), key=lambda x: (
        len(x[0]), x[0])) if k.startswith('test_')]
    only = None if not args.only else {int(x) for x in args.only.split(',')}
    with tempfile.TemporaryDirectory() as tmp:
        for i, t in enumerate(tests, 1):
            if only and i not in only:
                continue
            print(f'{i}. {t.__name__}')
            try:
                t(tmp)
            except Exception as e:  # noqa: BLE001 (report and go on)
                check(False, f'{type(e).__name__}: {e}')
    print(f'\n{failures} failure(s)')
    return 1 if failures else 0


if __name__ == '__main__':
    raise SystemExit(main())
