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
"""Benchmarks of the export of horizons (sedarch/io/result_export.py).

  python3 validation/export_benchmarks.py

Surfaces are written without the tectonics (FILE_FORMATS section 5); the
exports place every horizon at its position at the end of the run, with
the TECTONICS of the last step. Small runs are made in a temporary folder
and exported there; nothing is written into the repository.

 1. Subsidence ([[tectonics]], with a map): the top horizon equals
    SURFACE + TECTONICS of the last step exactly (result_horizons; the
    XYZ file to the 0.1 mm it holds), and the base horizon equals the
    bathymetry + TECTONICS where it is not eroded.
 2. The same run: a GRDECL corner depth equals -(SURFACE + TECTONICS)
    (the mean of the four nodes around an inner corner), to the 1 mm the
    file holds; the ParaView grid of step t is raised by the TECTONICS of
    step t.
 3. A run without structure: every export (VTS, PVD, NetCDF, GRDECL,
    ZMAP+, CPS-3, CSV, XYZ) the same bytes as with the horizons without
    TECTONICS (the export before this change).
 4. Horizontal motion with subsidence: each horizon is the one without
    TECTONICS plus the TECTONICS at its node (the plate under the moving
    ground), and the top horizon equals SURFACE + TECTONICS.
 5. fold_layers (example 38, run in the temporary folder): every exported
    horizon equals the horizon the run traced (its written surface less
    its lowering, which folding makes negative in places), raised by the
    final TECTONICS where erosion did not cut it (and, cut by the later
    traced horizons, everywhere): HORIZON_SHIFT is not clipped. A run with compaction alone: no negative HORIZON_SHIFT, and
    the ParaView series with the clip at its earlier steps.
"""

from __future__ import annotations

import os
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
sys.path.insert(0, ROOT)

from sedarch.io import result_export as rx  # noqa: E402

failures = 0


def check(ok, text):
    global failures
    failures += not ok
    print(f'  {"ok  " if ok else "FAIL"}   {text}')


def note(text):
    print(f'  note   {text}')


# ---------------------------------------------------------------------------
# Helpers

NX, NY, CELL = 12, 9, 100.0
EXPORTS = ('model.vts', 'model.pvd', 'model.nc', 'model.grdecl',
           'model.zmap', 'model.cps', 'model.csv', 'model.xyz')


def write_grid(path, g, name='BATHYMETRY'):
    """A map as a .grid text file (x fastest)"""
    with open(path, 'w') as f:
        f.write(f'NX = {g.shape[0]}\nNY = {g.shape[1]}\nCELLSIDE = '
                f'{CELL:g}\n{name} =\n')
        for row in g.T:  # one line per row of NX values
            f.write(' '.join(f'{v:.6g}' for v in row) + '\n')


def bathymetry():
    x = np.arange(NX)[:, None] * CELL
    y = np.arange(NY)[None, :] * CELL
    return -5.0 - 0.02 * x - 0.005 * y


def run(folder, structure='', more=''):
    """Run a small model in folder; returns its result path"""
    write_grid(os.path.join(folder, 'bathy.grid'), bathymetry())
    tect = np.linspace(0.5, 1.5, NX)[:, None] + 0 * np.arange(NY)[None, :]
    write_grid(os.path.join(folder, 'tect.grid'), tect, 'SUBSIDENCE')
    out = os.path.join(folder, 'result.gridb')
    with open(os.path.join(folder, 'run.toml'), 'w') as f:
        f.write(f'''title = "export benchmark"
output = "{out}"
[grid]
cellside = {CELL:g}
[bathymetry]
file = "{os.path.join(folder, 'bathy.grid')}"
[sediments]
diameters = [0.25, 0.02]
base_fractions = [0.5, 0.5]
[time]
start = 0
step_duration = 1
step_count = 8
sealevel = 0
[[growth]]
factor = 0.4
sed_id = 1
[[dispersion]]
factor = 2000
{structure.replace("@", folder)}
{more}
''')
    p = subprocess.run([sys.executable, '-m', 'sedarch',
                        os.path.join(folder, 'run.toml')], cwd=ROOT,
                       capture_output=True, text=True)
    if p.returncode:
        raise RuntimeError(p.stdout[-2000:] + p.stderr[-2000:])
    return out


def old_horizons(r, last):
    """The horizons without TECTONICS: result_horizons before this change"""
    shifted = len(r.shift) > last
    lateral = len(r.dx) > last

    def at(k):
        if not shifted:
            return r.surface[k]
        d = (r.shift[k] - r.shift[last]).astype(rx.F32)
        if not lateral:
            d = np.clip(d, rx.F32(0), rx.F32(1e30)).astype(rx.F32)
        return (r.surface[k] - d).astype(rx.F32)

    z = [None] * (last + 1)
    z[last] = at(last)
    for k in range(last - 1, -1, -1):
        z[k] = np.minimum(at(k), z[k + 1])
    return z


def export_all(r, folder):
    os.makedirs(folder, exist_ok=True)
    for name in EXPORTS:
        rx.export_result(r, os.path.join(folder, name), 1)


def files_of(folder):
    out = {}
    for d, _, fs in os.walk(folder):
        for f in fs:
            p = os.path.join(d, f)
            with open(p, 'rb') as h:
                out[os.path.relpath(p, folder)] = h.read()
    return out


def read_xyz_top(path, last):
    a = np.loadtxt(path)
    z = a[a[:, 3] == last, 2]
    return z.reshape(NY, NX).T


def zcorn(path):
    """ZCORN values of a GRDECL file (repeats n*v expanded)"""
    with open(path) as f:
        text = f.read()
    i = text.index('ZCORN')
    body = text[i + 5:text.index('/', i)].split()
    out = []
    for w in body:
        if '*' in w:
            n, v = w.split('*')
            out += [float(v)] * int(n)
        else:
            out.append(float(w))
    spec = text[text.index('SPECGRID') + 8:].split()
    return np.array(out), [int(v) for v in spec[:3]]


# ---------------------------------------------------------------------------
# Tests

SUBSIDE = '[[tectonics]]\nfactor = -3\nmap = "@/tect.grid"\n'


def with_tectonics(d):
    r = rx.read_result_steps(run(d, SUBSIDE))
    last = len(r.time) - 1
    tect = r.maps[last]['TECTONICS']
    z = rx.result_horizons(r, last)
    zo = old_horizons(r, last)
    note(f'TECTONICS at the end: {tect.min():.2f} to {tect.max():.2f} m')
    top = (r.surface[last] + tect).astype(rx.F32)
    check(np.array_equal(z[last], top), 'top horizon = SURFACE + TECTONICS '
          'of the last step, exactly')
    base = (r.surface[0] + tect).astype(rx.F32)
    kept = zo[0] == r.surface[0]
    check(kept.any() and np.array_equal(z[0][kept], base[kept]),
          f'base horizon = bathymetry + TECTONICS where not eroded '
          f'({int(kept.sum())} of {kept.size} nodes)')
    d_all = max(float(np.abs(zk - (ok + tect)).max())
                for zk, ok in zip(z, zo))
    check(d_all == 0.0, 'every horizon = the one without TECTONICS + '
          'TECTONICS, exactly')
    out = os.path.join(d, 'exp')
    export_all(r, out)
    xyz = read_xyz_top(os.path.join(out, 'model.xyz'), last)
    e = float(np.abs(xyz - top).max())
    check(e <= 5e-5, f'XYZ top horizon within {e:.1e} m of SURFACE + '
          'TECTONICS (written to 0.1 mm)')
    zc, (nx, ny, nz) = zcorn(os.path.join(out, 'model.grdecl'))
    zc = zc.reshape(nz, 2, ny, 2, nx, 2)
    # Top face of the top layer (K = 0, face 0), the corner between nodes
    # (i, j), (i + 1, j), (i, j + 1), (i + 1, j + 1) of cell (I, J) = (i, j)
    # far corner (side 1, e 1) is the node corner (i + 1, j + 1) of the
    # node grid: cell I spans nodes I - 1/2 .. I + 1/2
    worst = 0.0
    for i in range(1, nx - 1):
        for j in range(1, ny - 1):
            want = -float(top[i - 1:i + 1, j - 1:j + 1].astype(np.float64)
                          .mean())
            got = zc[0, 0, j, 0, i, 0]
            worst = max(worst, abs(got - want))
    check(worst <= 5e-4, f'GRDECL top corner depth = -(SURFACE + TECTONICS) '
          f'(mean of the four nodes) within {worst:.1e} m at every inner '
          'corner (written to 1 mm)')
    for t in (3, last):
        g = rx._state_grid(r, rx._node_xy(r), t)
        pts = g.points[:, 2].reshape(t + 1, NY, NX)
        want = (r.surface[t] + r.maps[t]['TECTONICS']).astype(rx.F32).T
        e = float(np.abs(pts[t] - want).max())
        check(e == 0.0, f'ParaView grid of step {t}: top at SURFACE + '
              f'TECTONICS of step {t} (sea level {r.sealevel[t]:g} m in the '
              'same frame)')


def without_structure(d):
    r = rx.read_result_steps(run(d))
    check(all('TECTONICS' not in m for m in r.maps), 'no TECTONICS in the '
          'result')
    export_all(r, os.path.join(d, 'new'))
    keep = rx.result_horizons
    rx.result_horizons = old_horizons
    try:
        export_all(r, os.path.join(d, 'old'))
    finally:
        rx.result_horizons = keep
    a, b = files_of(os.path.join(d, 'new')), files_of(os.path.join(d, 'old'))
    same = sorted(k for k in a if b.get(k) == a[k])
    diff = sorted(set(a) ^ set(b)) + sorted(k for k in a
                                            if k in b and b[k] != a[k])
    check(not diff and len(same) == len(a),
          f'{len(same)} files the same bytes as before'
          + (f'; differ: {diff}' if diff else ''))


def with_motion(d):
    more = ('[[horizontal_motion]]\nstart = 2\nend = 6\neast = 200\n')
    r = rx.read_result_steps(run(d, SUBSIDE, more))
    last = len(r.time) - 1
    note(f'lateral motion written: {len(r.dx) > last}')
    tect = r.maps[last]['TECTONICS']
    z = rx.result_horizons(r, last)
    zo = old_horizons(r, last)
    d_all = max(float(np.abs(zk - (ok + tect)).max())
                for zk, ok in zip(z, zo))
    check(len(r.dx) > last and d_all == 0.0,
          'horizontal motion: every horizon = the one without TECTONICS + '
          'TECTONICS at its node, exactly')
    top = (r.surface[last] + tect).astype(rx.F32)
    check(np.array_equal(z[last], top), 'top horizon = SURFACE + TECTONICS '
          'of the last step, exactly')
    export_all(r, os.path.join(d, 'exp'))
    check(True, 'all eight formats export')


def with_fold(d):
    from sedarch.model.simulation import Simulation
    name = 'examples/38_trishear_folded_layers/run.toml'
    out = os.path.join(d, 'result.gridb')
    here = os.getcwd()
    os.chdir(ROOT)
    try:
        with open(os.devnull, 'w') as null:
            sim = Simulation(name, err=null, settings=[f"output='{out}'"])
            ok = sim.run()
    finally:
        os.chdir(here)
    check(ok, 'example 38 runs (fold_layers)')
    r = rx.read_result_steps(out)
    last = len(r.time) - 1
    h = sim.horizons
    check(len(h.surfaces) == last + 1, f'{len(h.surfaces)} horizons traced '
          f'for {last + 1} surfaces')
    neg = min(float(g.min()) for g in r.shift)
    note(f'HORIZON_SHIFT down to {neg:.2f} m (folding raised horizons)')
    tect = r.maps[last]['TECTONICS']
    z = rx.result_horizons(r, last)
    chain = [(h.surfaces[k] - h.shifts[k]).astype(rx.F32)
             for k in range(last + 1)]
    low = [None] * (last + 1)
    low[last] = chain[last]
    for k in range(last - 1, -1, -1):
        low[k] = np.minimum(chain[k], low[k + 1])
    # Not eroded: below every later traced horizon (the run's cut flags are
    # kept only with compaction)
    worst, nodes = 0.0, 0
    for k in range(last + 1):
        keep = chain[k] <= low[k + 1] if k < last else \
            np.ones(chain[k].shape, bool)
        nodes += int(keep.sum())
        e = np.abs(z[k][keep] - (chain[k] + tect)[keep])
        worst = max(worst, float(e.max()) if e.size else 0.0)
    check(worst <= 1e-4, f'exported horizon = traced + TECTONICS within '
          f'{worst:.1e} m at {nodes} nodes where erosion did not cut it')
    worst = max(float(np.abs(z[k] - (low[k] + tect)).max())
                for k in range(last + 1))
    check(worst <= 1e-4, f'every horizon, cut by the later ones, within '
          f'{worst:.1e} m of the traced ones')
    zc = old_horizons(r, last)
    e = max(float(np.abs(z[k] - (zc[k] + tect)).max())
            for k in range(last + 1))
    note(f'with the old clip the horizons were up to {e:.2f} m off')


def with_compaction(d):
    # sand 0.49 and 3700 m; young mud 0.75 and 300 m (FILE_FORMATS, the
    # [compaction] key: typical values and example 25)
    more = ('[compaction]\nporosity = [0.49, 0.75]\n'
            'decay_length = [3700, 300]\n')
    r = rx.read_result_steps(run(d, SUBSIDE, more))
    last = len(r.time) - 1
    check(len(r.shift) > last and min(float(g.min()) for g in r.shift) >= 0,
          'compaction alone: HORIZON_SHIFT written, none negative')
    z = rx.result_horizons(r, last)
    zo = old_horizons(r, last)
    tect = r.maps[last]['TECTONICS']
    d_all = max(float(np.abs(zk - (ok + tect)).max())
                for zk, ok in zip(z, zo))
    check(d_all == 0.0, 'final horizons = the clipped ones without '
          'TECTONICS + TECTONICS, exactly (the clip changes nothing there)')
    for t in (2, 5):
        zt = rx.result_horizons(r, t)
        zot = old_horizons(r, t)
        tt = r.maps[t]['TECTONICS']
        e = max(float(np.abs(a - (b + tt)).max()) for a, b in zip(zt, zot))
        check(e == 0.0, f'step {t}: clipped as before, + TECTONICS of step '
              f'{t}, exactly')


TESTS = [('Subsidence: horizons with TECTONICS', with_tectonics),
         ('No structure: the same bytes as before', without_structure),
         ('Horizontal motion with subsidence', with_motion),
         ('fold_layers: horizons as traced', with_fold),
         ('Compaction alone: the clip kept', with_compaction)]


def main():
    for i, (name, fn) in enumerate(TESTS, 1):
        print(f'{i}. {name}')
        with tempfile.TemporaryDirectory() as d:
            fn(d)
    print('all ok' if not failures else f'{failures} FAILED')
    return 1 if failures else 0


if __name__ == '__main__':
    sys.exit(main())
