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
"""Benchmarks of the joints between the parts of the engine, one for each
fault of the integration review of 24 December 2026, on small grids.

  python3 validation/integration_benchmarks.py [--only N,N]

 1. continue_from keeps the lowering of the earlier horizons by compaction:
    the surfaces of a continued run are those of the run in one go.
 2. The viewer of sedarch_gui.py shows the surfaces of the engine's
    exports: with TECTONICS and compaction.
 3. So do the post-processor's result, 3D viewer and map exports.
 4. With [provenance], rivers and turbidity currents give each sediment its
    own porosity.
 5. Tides take from the basement its own mixture.
 6. Onshore drift takes nothing over a closed edge.
 7. Carbonate transport with sub-steps: the thresholds are for a step.
 8. Maps "of the step" hold all its sub-steps.
 9. Slab dunes: a restart gives the bytes of the run in one go.
10. continue_from keeps FAULT_BURIED.
11. Lateral motion moves cement, exposure and the carbonate platform's
    record of each column.
12. [[channel]] rivers do not cut rock of erodibility 0.
14. A wave base cuts at the mean sea level of the step.
15. A wave base works with zero diffusivity.

(13 of the review, rivers cutting cemented sediment, is a question of the
law and is not changed.) Every run is made in a scratch folder.
"""

from __future__ import annotations

import argparse
import os
import sys
import tempfile
from types import SimpleNamespace

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import loop_benchmarks as L  # noqa: E402
from loop_benchmarks import (ROOT, bowl, check, copy_example,  # noqa: E402
                             read_bytes, run_cli, run_example, scratch,
                             simulate)

POSTPRO = os.path.join(ROOT, '..', 'SedArchPostPro_v1')


def grid(z):
    return '[' + ', '.join('[' + ', '.join(f'{v:.6g}' for v in row) + ']'
                           for row in z) + ']'


def head(bathy, n=4, dt=5, sub=1, sea='[[0, 0], [1000, 0]]',
         diameters='[1, 0.1]', base='[0.5, 0.5]', cellside=100):
    """The first tables of a run file (for simulate)"""
    return ('output = "{o}"\n[grid]\ncellside = %s\n[bathymetry]\n'
            'values = %s\n[sediments]\ndiameters = %s\n'
            'base_fractions = %s\n[time]\nstart = 0\nstep_duration = %s\n'
            'step_count = %s\nsubsteps = %s\nsealevel = 0\n'
            'sealevel_curve = %s\n' % (cellside, bathy, diameters, base, dt,
                                       n, sub, sea))


def run(text, d, what=''):
    sim = simulate(text, d)
    if not sim.ran:
        raise RuntimeError(what + ' the run failed: ' + sim.log_text[-600:])
    return sim


RIVER = ('[[channel]]\nfactor = 1\n'
         'sources = [[400, 400, 20, 2e-4, 2e-4]]\n')
COMPACT = ('[compaction]\nporosity = [0.4, 0.7]\n'
           'decay_length = [1000, 500]\n')


def continued(d, extra, n=4, dt=5, **kw):
    """A run of n steps in one go and as two halves, with the tables of
    extra; returns the two results"""
    whole = os.path.join(d, 'whole')
    half = os.path.join(d, 'half')
    os.makedirs(whole)
    os.makedirs(half)
    text = head(bowl(), n=n, dt=dt, **kw) + extra
    run(text, whole)
    run(text.replace(f'step_count = {n}\n', f'step_count = {n // 2}\n'), half)
    cont = ('continue_from = "%s"\noutput = "{o}"\n[time]\n'
            'step_duration = %s\nstep_count = %s\nsealevel = 0\n'
            'sealevel_curve = [[0, 0], [1000, 0]]\n' %
            (os.path.join(half, 'r.gridb'), dt, n - n // 2)) + extra
    run(cont, d, 'continued:')
    return os.path.join(whole, 'r.gridb'), os.path.join(d, 'r.gridb')


def engine_horizons(path):
    from sedarch.io.result_export import read_result_steps, result_horizons
    r = read_result_steps(path)
    return np.array(result_horizons(r, len(r.surface) - 1))


def map_of_steps(path, names):
    """The maps of the result at path whose keyword starts with one of
    names (SURFACE_<t> for SURFACE), in file order"""
    from sedarch.io.records import read_records
    from sedarch.io.surface_names import canonical_keyword
    from sedarch.numerics import REAL
    out = []
    for r in read_records(path, REAL):
        key = canonical_keyword(r.keyword)
        if r.kind != 'empty' and any(
                key == n or (n == 'SURFACE' and key.startswith('SURFACE_'))
                for n in names):
            out.append(np.asarray(r.map(), np.float64))
    return out


# 1 ------------------------------------------------------------------------

GROWTH = ('[[growth]]\nfactor = 2\nsed_id = 2\n'
          'level_curve = [[-1000, 1], [1000, 1]]\n')


def continue_horizons(d):
    a, b = continued(d, GROWTH + COMPACT, dt=100)
    ha, hb = engine_horizons(a), engine_horizons(b)
    from sedarch.io.result_export import read_result_steps
    low = float(np.max(np.abs(np.array(read_result_steps(a).surface) - ha)))
    gap = float(np.max(np.abs(ha - hb)))
    check(low > 0.1 and gap < 0.01 * low,
          f'continued run: its horizons differ from the run in one go by '
          f'at most {gap:.2e} m (compaction has lowered them up to '
          f'{low:.2f} m)')


# 2, 3 ---------------------------------------------------------------------

def shown_run(d):
    """A run whose horizons compaction and uplift move"""
    run(head(bowl(), dt=100) + GROWTH + COMPACT +
        '[[tectonics]]\nfactor = 0.05\n', d)
    path = os.path.join(d, 'r.gridb')
    return path, engine_horizons(path)


def app_viewer(d):
    path, want = shown_run(d)
    try:
        import sedarch_gui
    except ImportError as e:
        check(False, f'sedarch_gui cannot be imported: {e}')
        return
    r = sedarch_gui.parse_output(path)
    got = getattr(r, 'horizons', None)
    if not got:
        got = [np.asarray(x) for x in r.tops]
        for k in range(len(got) - 2, -1, -1):
            got[k] = np.minimum(got[k], got[k + 1])
    got = np.array(got)
    gap = float(np.abs(got - want).max()) if got.shape == want.shape \
        else float('inf')
    check(gap < 1e-4, f'the surfaces of the app viewer are within {gap:.2e} '
          'm of those of the engine exports')


def post_processor(d):
    path, want = shown_run(d)
    sys.path.insert(0, POSTPRO)
    from sedarchpostpro.core.gridfile import read_result
    from sedarchpostpro.model.exporters import eroded
    from sedarchpostpro.model.grid_parser import GridParser
    r = read_result(path)
    last = r.nsteps - 1
    z = r.horizons(last) if hasattr(r, 'horizons') else r.eroded(r.surface)
    m = GridParser.load(path)
    zm = np.array([np.asarray(a).T for a in eroded(m, last)])
    for what, got in (('result and file exports', z),
                      ('3D viewer and map exports', zm)):
        gap = float(np.abs(np.asarray(got) - want).max())
        check(gap < 1e-4, f'post-processor, {what}: surfaces within '
              f'{gap:.2e} m of the engine')


# 4 ------------------------------------------------------------------------

def provenance_porosity(d):
    for name, table in (
            ('rivers', RIVER),
            ('turbidity currents', '[[channel]]\nfactor = 1\n'
             'event_period = 0.1\nevent_duration = 3600\nsources = [[400, 400, 20, 2e-4, 2e-4]]\n')):
        sub = os.path.join(d, name[0])
        os.makedirs(sub)
        sim = run(head(bowl(), n=1, dt=1) + table + COMPACT +
                  '[provenance]\n', sub, name)
        p = next(p for p in sim.transport
                 if getattr(p, 'settings', None) is not None)
        got = np.asarray(p.settings.porosity
                         if hasattr(p.settings, 'porosity')
                         else 1 - p.settings.solid)
        g = sim.state.strata.ncopy
        want = np.repeat([0.4, 0.7], g)
        check(g > 1 and got.shape == want.shape and np.allclose(got, want),
              f'{name} with [provenance]: porosity {got.tolist()}, want '
              f'{want.tolist()}')


# 5 ------------------------------------------------------------------------

def tide_basement(d):
    from sedarch.core.strata import Strata
    from sedarch.numerics import REAL
    from sedarch.processes import tides
    nx, ny = 30, 5
    top = np.repeat(np.linspace(0.5, -30, nx)[::-1][:, None], ny,
                    axis=1).astype(REAL)
    fracs = np.array([0.7, 0.3])
    strata = Strata(nx, ny, fracs)
    strata.open_layer()
    spec = SimpleNamespace(range=4.0, time_curve=[], factor=1.0,
                           critical_velocity=np.array([0.05, 0.4]),
                           period=12.42, open_depth=10.0, excursion=2000.0)
    totals = tides.TideTotals()
    tides.move_by_tides(top, strata, 200.0, 0.0, 0.5, 0.0, [1.0, 0.1], spec,
                        totals)
    held = strata.store[:, :strata.count].sum(axis=(0, 1), dtype=np.float64)
    held += totals.lost_each / 200.0**2  # Out over the grid edges
    part = held / held.sum()
    check(held.sum() > 0 and np.allclose(part, fracs, atol=1e-6),
          f'tides: {held.sum():.3g} m of basement turned into layers or '
          f'carried off the grid, its fractions {part[0]:.4f}, '
          f'{part[1]:.4f} (basement 0.7, 0.3)')


# 6 ------------------------------------------------------------------------

def drift_closed(d):
    from sedarch.core.strata import Strata
    from sedarch.numerics import REAL
    from sedarch.processes import wave_drift as wd
    nx, ny, cs = 40, 10, 50.0
    depth = 12 - np.arange(nx) * 0.25
    top = np.repeat(-depth[:, None], ny, axis=1).astype(REAL)
    one = np.ones((nx, ny))
    fields = {'dissipation': 100 * one, 'sx': one, 'sy': 0 * one,
              'ubot': one, 'cratio': one}
    for edges in (None, ['closed'] * 4):
        t = top.copy()
        strata = Strata(nx, ny, [0.5, 0.5])
        strata.open_layer()
        more = {} if edges is None else {'edges': edges}
        lost = wd.drift_sediment(t, strata, cs, 0.0, 0.01, 0.0, fields, 1e-4,
                                 8.0, [0.25, 0.5], [1.0, 1.0], 0.1, **more)
        lost = float(np.sum(lost))
        if edges is None:
            check(lost > 0, f'drift, open edges: {lost:.3g} m3 leave')
        else:
            dv = float((t.astype(float) - top).sum()) * cs * cs
            check(lost == 0 and abs(dv) < 1e-3,
                  f'drift, closed edges: {lost:.3g} m3 leave, volume changes '
                  f'by {dv:.3g} m3')


# 7, 8 ---------------------------------------------------------------------

def platform(transport):
    x = np.linspace(-3, -25, 12)
    bathy = grid(np.repeat(x[None, :], 6, axis=0))
    text = head(bathy, n=1, dt=1, sub='SUB', base='[0, 1]',
                diameters='[0.5, 0.1]', cellside=200)
    text += ('[carbonatePlatform]\nrandom_seed = 1\n' + transport +
             '[[carbonatePlatform.factory]]\nname = "reef"\nsediment = 1\n'
             'max_rate = 1\nextinction = 0.01\nsaturation = 60\n'
             'max_depth = "light"\n')
    return text


def carbonate_thresholds(d):
    text = platform('cross_platform_transport = true\nflow_stress = 20\n'
                    'current_azimuth = 90\nentrain_min_thickness = 0.5\n')
    text += ('transported_sediment = 2\ntransport_fraction = 0.8\n'
             'grain_size = 0.0005\nrepose_angle = 20\n')
    part = []
    for sub in (1, 4):
        p = os.path.join(d, str(sub))
        os.makedirs(p)
        sim = run(text.replace('SUB', str(sub)), p)
        m = sim.state.env_maps
        part.append(float(m['CARB_GRAVITY'].sum()) /
                    float(m['CARB_REEF'].sum()))
    check(part[0] > 0.01 and part[1] > 0.5 * part[0],
          f'carbonate transport: {100 * part[0]:.1f} % of the step\'s '
          f'production moved with 1 sub-step, {100 * part[1]:.1f} % with 4')


def step_maps(d):
    sim = run(platform('').replace('SUB', '4'), d)
    made = float(sim.state.env_maps['CARB_REEF'].sum())
    laid = float(sim.state.strata.store.sum())
    check(abs(made - laid) <= 1e-5 * laid,
          f'4 sub-steps: CARB_REEF sums to {made:.5g} m, laid in the step '
          f'{laid:.5g} m')
    # dunes: the wind alone moves the surface
    num = '84'
    p = scratch('integ_')
    code, log, path, _ = run_example(num, 1, p, sets=['time.substeps=3'])
    if code:
        check(False, 'example 84 failed: ' + log[-300:])
        return
    top = map_of_steps(path, ('SURFACE', 'BATHYMETRY'))
    change = top[-1] - top[0]
    net = (map_of_steps(path, ('AEOLIAN_DEPOSITION',))[-1] -
           map_of_steps(path, ('AEOLIAN_EROSION',))[-1])
    dust = map_of_steps(path, ('AEOLIAN_DUST',))
    if dust:
        net = net + dust[-1]
    gap = float(np.abs(net - change).max())
    size = float(np.abs(change).max())
    check(size > 0 and gap < 0.01 * size,
          f'wind, 3 sub-steps: deposition less erosion of the step is within '
          f'{gap:.2e} m of the surface change (up to {size:.2e} m)')


# 9 ------------------------------------------------------------------------

def dune_restart(d):
    extra = '[checkpoint]\nevery = 3\nkeep = "all"\n'
    code, log, path, _ = run_example('84', 6, d, extra=extra)
    if code:
        check(False, 'example 84 failed: ' + log[-300:])
        return
    whole = read_bytes(path)
    run_file = copy_example('84', d)
    ck = path.rsplit('.', 1)[0] + '_3.ckpt'
    code, log, _ = run_cli(run_file, d, [f'output="{path}"',
                                         'time.step_count=6'],
                           ['--restart', ck])
    same = not code and read_bytes(path) == whole
    check(same, 'slab dunes restarted at step 3 of 6: ' +
          ('the bytes of the run in one go' if same else
           'another result ' + (log[-300:] if code else '')))


# 10 -----------------------------------------------------------------------

def fault_buried(d):
    extra = ('[[growth]]\nfactor = 5\nsed_id = 1\n'
             'level_curve = [[-1000, 1], [1000, 1]]\n'
             '[[fault]]\nfactor = 5.773503\n'
             'time_curve = [[0, 1], [20, 1], [20.001, 0]]\ntype = "reverse"\ndip = 30\n'
             'hw_side = 1\ntaper = "none"\nprofile = "fault_bend"\n'
             'detachment_depth = 500\nlateral = true\nlateral_decay = 0\n'
             'trace = [[400, 2000], [400, -1000]]\n'
             '[structure]\nstack_thrusts = true\n')
    a, b = continued(d, extra, dt=10)
    ga = map_of_steps(a, ('FAULT_BURIED',))[-1]
    gb = map_of_steps(b, ('FAULT_BURIED',))[-1]
    top = float(np.max(ga))
    gap = float(np.max(np.abs(np.asarray(ga, float) - np.asarray(gb, float))))
    check(top > 1 and gap < 0.01 * top,
          f'continued run (the fault stopped at the break): FAULT_BURIED within {gap:.2e} m of the run in one '
          f'go (up to {top:.1f} m)')


# 11 -----------------------------------------------------------------------

def moved_columns(d):
    text = platform('soil_rate = 0.01\nsoil_sediment = 2\n').replace('SUB', '1')
    text = text.replace('diameters = [0.5, 0.1]', 'diameters = [0.5, 100]')
    text += ('[cementation]\nfrom = [1]\nto = [2]\nmarine_rate = 1\n'
             'marine_depth = 5\n'
             '[[horizontal_motion]]\nstart = 0\nend = 1\neast = 200\n')
    sim = run(text, d)
    s = sim.state
    nx, ny = s.top.shape
    p = next(p for p in sim.transport if p.name == 'carbonate platform')
    # tell the columns apart, then move each node to the next in x
    mark = np.arange(nx * ny, dtype=np.float64).reshape((nx, ny), order='F')
    s.cement = mark.astype(s.top.dtype)
    s.exposure = mark.astype(s.top.dtype)
    p.state = mark.astype(np.int16)
    p.soil_map = mark.ravel(order='F').copy()
    src = np.arange(nx * ny)
    src = np.where(src % nx > 0, src - 1, src)
    sim.move_columns(src, np.zeros((nx, ny), s.top.dtype))
    for what, got in (('cement', s.cement), ('exposure', s.exposure),
                      ('carbonate occupant', p.state),
                      ('carbonate soil', p.soil_map)):
        ok = np.array_equal(np.ravel(got, order='F'), src)
        check(ok, f'{what} ' + ('moves' if ok else 'does not move') +
              ' with the columns')


# 12 -----------------------------------------------------------------------

def rock_not_cut(d):
    x = np.linspace(60, -5, 16)
    bathy = grid(np.repeat(x[None, :], 7, axis=0) +
                 np.abs(np.arange(7) - 3)[:, None])
    cut = {}
    for e in (1, 0):
        p = os.path.join(d, str(e))
        os.makedirs(p)
        text = head(bathy, n=1, dt=1) + (
            '[[channel]]\nfactor = 1\nsources = [[100, 300, 500, 1e-6, 1e-6]]\n'
            '[stream_power]\nerodibility = 1e-9\nm = 0.5\nn = 1\n'
            'runoff = 1\ntransport = 0\nsediment_erodibility = 1\n'
            'plume_length = 100\n'
            f'[[bedrock_unit]]\nbase = -1000\nerodibility = {e}\n'
            'fractions = [0.5, 0.5]\n')
        sim = run(text, p)
        rv = next(x for x in sim.transport if x.name == 'rivers')
        cut[e] = sum(x.rock for x in rv.runs.values())
    check(cut[1] > 1 and cut[0] == 0,
          f'[[channel]] river: {cut[1]:.3g} m3 cut from rock of erodibility '
          f'1, {cut[0]:.3g} m3 from rock of erodibility 0')


# 14, 15 -------------------------------------------------------------------

def wave_base_run(d, sea, diffusivity):
    x = np.linspace(-2, -30, 10)
    bathy = grid(np.repeat(x[None, :], 5, axis=0))
    text = head(bathy, n=1, dt=1, sea=sea) + (
        f'[[dispersion]]\ndiffusivity = {diffusivity}\nwave_base = 10\n')
    return run(text, d).state


def wave_base_mean(d):
    s = wave_base_run(d, '[[0, 0], [1, 10]]', 1e-9)
    z = float(s.top.max())
    check(abs(z + 5) < 0.01,
          f'wave base 10 m, sea rising 0 to 10 m in the step: the floor is '
          f'cut to {z:.3f} m (mean sea level 5 m: -5 m)')


def wave_base_alone(d):
    s = wave_base_run(d, '[[0, 0], [1000, 0]]', 0)
    z = float(s.top.max())
    check(abs(z + 10) < 0.01, f'wave base 10 m with diffusivity 0: the floor '
          f'is cut to {z:.3f} m')


TESTS = {1: continue_horizons, 2: app_viewer, 3: post_processor,
         4: provenance_porosity, 5: tide_basement, 6: drift_closed,
         7: carbonate_thresholds, 8: step_maps, 9: dune_restart,
         10: fault_buried, 11: moved_columns, 12: rock_not_cut,
         14: wave_base_mean, 15: wave_base_alone}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--only', default='')
    args = ap.parse_args()
    only = [int(x) for x in args.only.split(',') if x]
    sys.path.insert(0, ROOT)
    for num, test in TESTS.items():
        if only and num not in only:
            continue
        print(f'{num}. {test.__name__}')
        with tempfile.TemporaryDirectory(prefix='integ_') as d:
            try:
                test(d)
            except Exception as e:  # a test that cannot run has failed
                check(False, f'{type(e).__name__}: {str(e)[-900:]}')
    print(f'{L.failures} failure(s)')
    return 1 if L.failures else 0


if __name__ == '__main__':
    sys.exit(main())
