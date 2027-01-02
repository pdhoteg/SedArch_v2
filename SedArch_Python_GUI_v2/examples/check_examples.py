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
"""Measures and figures for the example runs.

    python examples/check_examples.py            # every example with a result
    python examples/check_examples.py 04_birdsfoot_lobes ...

For each example it reads output/result.gridb, prints measures to compare
with the analog named in NOTE.md and writes output/summary.png: initial and
final surface with the shorelines, deposit thickness and composition, and a
west-east and a south-north section coloured by composition. Where the
run wrote synthetic seismic (output/*.sgy) and wells (output/*.las) it also
checks them and draws output/seismic.png; where it tracked provenance
(PROV_ maps) it draws output/provenance.png: the deposit and the sections
coloured by source, and the source logs of the wells; where it classed
facies (FACIES maps) it draws output/facies.png: net-to-gross, the part of
the net in the largest body, the facies logs of the wells and sections by
facies and by net body. Where the run wrote checkpoints (output/*.ckpt) it
lists them and checks their headers. Where it exported the reservoir
formats (output/model.grdecl, ...) it reads them back, compares them with
the result and draws output/reservoir.png; where it wrote a sediment budget
(output/budget.csv) it checks it against the log and the layers and draws
output/budget.png; where it imported an interpretation (interpretation/)
it places the files on the grid again and draws output/imported.png; where
it measured systems tracts (output/sequence.csv) it checks them and draws
output/sequence.png. For an ensemble or
calibration (ensemble.toml) it reports output/ensemble and draws
output/summary.png. The measures and the figure come from sedarch_check.py,
which works on any result.
"""

from __future__ import annotations

import math
import os
import struct
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

from sedarch_check import (Result, measures, figure, colours,  # noqa: E402
                           read_gridb,
                           _section, TYPE_COLORS)

# Sediments named by their role where the grain size does not tell them apart
NAMES = {'08_ooid_ramp': ['ooids', 'skeletal sand'],
         '09_windward_rim': ['bound reef', 'reef sand', 'sand of quiet water'],
         '13_basin_floor_lobes': ['sand, 0.105 mm', 'coarse mud (3 mm/s)',
                                  'fine mud (1 mm/s)'],
         '06_tidal_funnel': ['older ground', 'sand', 'mud'],
         '15_halfgraben_lake': ['gravel', 'sand', 'silt and clay',
                                'carbonate mud'],
         '21_incised_valley_fill': ['older ground', 'gravel', 'sand', 'mud']}

# Section lines: (west-east row y in km, south-north column x in km)
SECTIONS = {'01_scree_apron': (5.2, 3.5),
            '03_sinuous_floodbelt': (45.0, 110.0),
            '06_tidal_funnel': (50.0, 100.0),
            '15_halfgraben_lake': (14.2, 11.0),
            '16_thrustfront_wedge': (5.0, 6.0),
            '17_releasing_bend_trough': (12.6, 19.0),
            '21_incised_valley_fill': (75.0, 90.0),
            '08_ooid_ramp': (5.0, 2.5),
            '09_windward_rim': (0.5, 2.9),
            '10_lagoon_ring': (5.0, 8.0), '12_pinnacle_field': (4.5, 7.5),
            '13_basin_floor_lobes': (32.0, 25.0),
            '14_gullied_slope': (2.4, 6.0),
            '28_offset_fan_belt': (5.0, 5.5),
            '33_detachment_fold_growth': (5.0, 9.0),
            '40_fan_delta_collapse': (3.0, 2.8),
            '43_pelagic_drape_ccd': (5.0, 7.0),
            '45_salt_withdrawal_minibasins': (2.0, 12.5),
            '52_synthetic_seismic_margin': (5.0, 11.5),
            '53_rift_provenance_fans': (5.0, 7.5),
            '54_shoreface_facies_cycles': (5.0, 8.5),
            '55_gulf_rift_checkpoints': (5.2, 6.2),
            '57_deltaic_reservoir_export': (7.5, 8.0),
            '58_shelf_sediment_budget': (5.0, 5.0),
            '59_imported_fault_interpretation': (5.0, 5.0),
            '60_shelf_systems_tracts': (5.0, 5.0),
            '61_upland_river_margin': (5.0, 9.0),
            '67_orographic_rain_shadow': (20.0, 50.0)}


# ------------------------------------------------------------- synthetics

def read_segy(path):
    """Traces (n, ns), sample interval (ms), and per trace (inline,
    crossline, cdp x, cdp y, elevation) of a SEG-Y file written by SedArch"""
    with open(path, 'rb') as f:
        b = f.read()
    dt = struct.unpack('>H', b[3216:3218])[0] / 1000.0
    ns = struct.unpack('>H', b[3220:3222])[0]
    size = 240 + 4 * ns
    n = (len(b) - 3600) // size
    tr = np.zeros((n, ns), np.float32)
    head = []
    for k in range(n):
        o = 3600 + k * size
        h = b[o:o + 240]
        il, xl = struct.unpack('>ii', h[188:196])
        x, y = struct.unpack('>ii', h[180:188])
        elev = struct.unpack('>i', h[44:48])[0]
        head.append((il, xl, x / 100, y / 100, elev / 100))
        tr[k] = np.frombuffer(b, '>f4', ns, o + 240)
    return tr, dt, np.array(head)


def read_las(path):
    """Well name, x, y and the curves (name -> array; null as NaN) with
    the other values of the ~Well section (name -> number)"""
    well, x, y, names, rows = '', 0.0, 0.0, [], []
    params = {}
    section = ''
    with open(path) as f:
        for line in f:
            if line.startswith('~'):
                section = line[1].upper()
                continue
            if section == 'W':
                key = line.split('.')[0].strip()
                val = line[line.index('.') + 1:line.rindex(':')].split(
                    None, 1)[-1].strip()
                if key == 'WELL':
                    well = val
                elif key == 'X':
                    x = float(val)
                elif key == 'Y':
                    y = float(val)
                elif key not in ('STRT', 'STOP', 'STEP', 'NULL'):
                    params[key] = float(val)
            elif section == 'C':
                names.append(line.split('.')[0].strip())
            elif section == 'A' and line.strip():
                rows.append([float(v) for v in line.split()])
    a = np.array(rows).reshape(-1, len(names))
    a[a == -999.25] = np.nan
    curves = {n: a[:, i] for i, n in enumerate(names)}
    curves.update(params)                          # BASE, TBASE, DATUM, SEA
    return well, x, y, curves


def ricker(t, f):
    a = (np.pi * f * t) ** 2
    return np.where(a > 40, 0.0, (1 - 2 * a) * np.exp(-a))


def rock(phi, vm, rhom, vf=1500.0, rhof=1030.0):
    """Velocity of the synthetics (Raymer-Hunt-Gardner, Wood, slowness
    interpolated between porosities 0.37 and 0.47)"""
    def raymer(p):
        return (1 - p) ** 2 * vm + p * vf

    def wood(p):
        rho = p * rhof + (1 - p) * rhom
        comp = p / (rhof * vf * vf) + (1 - p) / (rhom * vm * vm)
        return np.sqrt(1 / (rho * comp))
    if phi <= 0.37:
        return raymer(phi)
    if phi >= 0.47:
        return wood(phi)
    a = (phi - 0.37) / 0.10
    return 1 / ((1 - a) / raymer(0.37) + a / wood(0.47))


def check_well(c, run, trace, dt):
    """Check a synthetic well against the rock physics and the trace:
    velocity and density made again from its porosity and fractions
    (largest relative difference), and the trace made again from its
    impedance blocks (correlation with the SEG-Y trace)"""
    import tomllib
    sy = tomllib.loads(run)['synthetic']
    seds = sorted(k for k in c if k.startswith('SED') and k[3:].isdigit())
    n = len(seds)

    def per(key, d):
        v = sy.get(key, d)
        return np.array(v if isinstance(v, list) else [v] * n, float)
    vm, rhom = per('matrix_velocity', 0), per('grain_density', 2650)
    vf, rhof = sy.get('fluid_velocity', 1500), sy.get('fluid_density', 1030)
    ib = sy.get('basement_velocity', 4500) * sy.get('basement_density', 2600)
    f = sy['frequency']
    ok = np.isfinite(c['VP'])
    if not ok.any():
        return np.nan, np.nan
    fr = np.array([c[k][ok] for k in seds])
    fr = fr / fr.sum(0)
    phi = c['PHI'][ok]
    vmat = 1 / (fr / vm[:, None]).sum(0)
    rm = (fr * rhom[:, None]).sum(0)
    v = np.array([rock(p, a, b, vf, rhof) for p, a, b in zip(phi, vmat, rm)])
    rho = phi * rhof + (1 - phi) * rm
    err = max(np.max(np.abs(v / c['VP'][ok] - 1)),
              np.max(np.abs(rho / c['RHOB'][ok] - 1)))
    # Impedance blocks: an interface half a step above the first sample
    # of a new value; the sea above, the basement below
    ai = c['AI'][ok] * 1e3
    tw = c['TWT'][ok] * 1e-3
    above = rhof * vf if c['SEA'] > c['ELEV'][0] else ai[0]
    st, sr = [], []
    for i in range(len(ai)):
        if ai[i] != above:
            t = tw[i] if i == 0 else 0.5 * (tw[i - 1] + tw[i])
            st.append(t)
            sr.append((ai[i] - above) / (ai[i] + above))
            above = ai[i]
    st.append(c['TBASE'] * 1e-3)
    sr.append((ib - above) / (ib + above))
    st, sr = np.array(st), np.array(sr)
    tt = np.arange(trace.size) * dt * 1e-3
    win = (tt > tw[0] - 0.01) & (tt < c['TBASE'] * 1e-3 + 0.01)
    own = (sr[None, :] * ricker(tt[win, None] - st[None, :], f)).sum(1)
    return err, float(np.corrcoef(own, trace[win])[0, 1])


def seismic_report(r, name, folder, path):
    """Check the synthetic seismic and wells of a run and draw them"""
    import glob
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    run = open(os.path.join(HERE, name, 'run.toml')).read()
    freq = float(run.split('frequency =')[1].split()[0])
    lines = {os.path.basename(p)[:-4]: read_segy(p)
             for p in sorted(glob.glob(os.path.join(folder, '*.sgy')))}
    wells = [read_las(p) for p in sorted(glob.glob(os.path.join(folder,
                                                                '*.las')))]
    cs = r.cellside
    print('  synthetic seismic (Ricker {:g} Hz)'.format(freq))
    for k, (tr, dt, hd) in lines.items():
        print(f'    {k:18s} {tr.shape[0]} traces x {tr.shape[1]} samples '
              f'of {dt:g} ms, peak amplitude {np.abs(tr).max():.3f}')
    dip = next(iter(lines.values()))
    for well, x, y, c in wells:
        ok = np.isfinite(c['VP'])
        h, t0, t1 = c['BASE'], c['TWT'][0], c['TBASE']
        vint = 2 * h / ((t1 - t0) * 1e-3) if t1 > t0 else np.nan
        sand = np.nanmean(c['SED2'][ok]) if ok.any() else np.nan
        # Same trace in the SEG-Y line (by its coordinates)
        tr, dt, hd = dip
        j = np.argmin(np.hypot(hd[:, 2] - x, hd[:, 3] - y))
        trace = tr[j]
        tt = np.arange(trace.size) * dt
        seis = np.interp(c['TWT'], tt, trace)
        tie = np.corrcoef(seis, c['SYN'])[0, 1]
        rock_err, rec = check_well(c, run, trace, dt)
        print(f'    well {well}: {h:.1f} m of deposit in {t1 - t0:.1f} ms '
              f'(mean velocity {vint:.0f} m/s), porosity '
              f'{np.nanmax(c["PHI"]):.2f} to {np.nanmin(c["PHI"]):.2f}, '
              f'sand {sand * 100:.0f} %, top Vp {c["VP"][0]:.0f} m/s; '
              f'tie SEG-Y/LAS r = {tie:.4f}; from the logs: velocity and '
              f'density within {rock_err * 100:.4f} %, trace r = {rec:.3f}')

    fig = plt.figure(figsize=(15, 11))
    gs = fig.add_gridspec(3, 4, height_ratios=[1, 1, 1.15])
    ysec = SECTIONS.get(name, (5.0, 8.0))[0]
    iy = min(int(round(ysec * 1000 / cs)), r.ny - 1)
    xk = np.arange(r.nx) * cs / 1000
    a = fig.add_subplot(gs[0, :])
    _section(a, r, xk, r.surf[:, :, iy], colours(r)[:, :, iy],
             f'Geological dip section at y = {ysec:g} km')
    for well, x, y, c in wells:
        a.axvline(x / 1000, color='m', lw=1)
        a.text(x / 1000, a.get_ylim()[0], ' ' + well, color='m',
               fontsize=8, ha='left', va='bottom')
    for row, (k, (tr, dt, hd)) in zip((1, 2), lines.items()):
        if row == 2:
            a = fig.add_subplot(gs[2, :2])
        else:
            a = fig.add_subplot(gs[1, :])
        along = hd[:, 2] if np.ptp(hd[:, 2]) > np.ptp(hd[:, 3]) else hd[:, 3]
        along = along / 1000
        v = np.percentile(np.abs(tr), 99.5)
        busy = np.nonzero(np.abs(tr).max(0) > 0.02 * v)[0]
        t0 = max(busy[0] - 10, 0) * dt
        t1 = min(busy[-1] + 10, tr.shape[1] - 1) * dt
        a.imshow(tr.T, aspect='auto', cmap='seismic', vmin=-v, vmax=v,
                 extent=[along[0], along[-1], tr.shape[1] * dt, 0])
        a.set_ylim(t1, t0)
        a.set_ylabel('two-way time (ms)')
        a.set_xlabel('km')
        a.set_title(f'Synthetic seismic: {k} (Ricker {freq:g} Hz; red: '
                    'impedance increase)')
        if row == 1:
            for well, x, y, c in wells:
                a.axvline(x / 1000, color='m', lw=0.8)
    # Logs of the deepest well against the trace
    well, x, y, c = max(wells, key=lambda w: np.nanmax(w[3]['DEPT']))
    tr, dt, hd = dip
    j = np.argmin(np.hypot(hd[:, 2] - x, hd[:, 3] - y))
    tt = np.arange(tr.shape[1]) * dt
    ok = np.isfinite(c['VP'])
    a = fig.add_subplot(gs[2, 2])
    a.plot(c['VP'][ok], c['TWT'][ok], 'k', lw=1, label='Vp (m/s)')
    a.plot(c['RHOB'][ok], c['TWT'][ok], 'g', lw=1, label='density (kg/m3)')
    a.set_ylim(c['TWT'][ok][-1] + 5, c['TWT'][0] - 5)
    a.set_ylabel('two-way time (ms)')
    a.legend(fontsize=7, loc='lower left')
    a.set_title(f'{well}: logs')
    b = fig.add_subplot(gs[2, 3], sharey=a)
    sand = c['SED2'][ok] + c['SED1'][ok]
    b.fill_betweenx(c['TWT'][ok], 0, sand, color=TYPE_COLORS['sand'],
                    step='mid', label='sand + gravel fraction')
    b.plot(tr[j] / max(np.abs(tr[j]).max(), 1e-9) * 0.5 + 0.5, tt, 'b',
           lw=1, label='trace (SEG-Y)')
    b.plot(c['SYN'] / max(np.abs(tr[j]).max(), 1e-9) * 0.5 + 0.5,
           c['TWT'], 'r:', lw=1.5, label='SYN (LAS)')
    b.set_xlim(0, 1)
    b.legend(fontsize=7, loc='lower left')
    b.set_title(f'{well}: lithology and synthetic')
    title = open(os.path.join(HERE, name, 'run.toml')).readline()[2:].strip()
    fig.suptitle(f'{name}: {title}', fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


# ------------------------------------------------------------- provenance

SOURCE_COLORS = [(0.55, 0.55, 0.55), (0.15, 0.45, 0.85), (0.85, 0.35, 0.15),
                 (0.20, 0.65, 0.30), (0.75, 0.25, 0.70), (0.95, 0.75, 0.15),
                 (0.40, 0.80, 0.85), (0.50, 0.30, 0.10)]


def source_colours(r, k_from=1):
    """RGB of each deposit layer from the parts of its sources"""
    cols = np.array([SOURCE_COLORS[i % len(SOURCE_COLORS)]
                     for i in range(len(r.sources))])
    f = r.prov[k_from:]
    s = f.sum(axis=1, keepdims=True)
    f = np.where(s > 0, f / np.where(s > 0, s, 1), 0)
    return np.einsum('kixy,ic->kxyc', f, cols)


def provenance_report(r, name, folder, path):
    """Sources of the deposit: map and sections coloured by source, and
    the source logs of the synthetic wells"""
    import glob
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    cs = r.cellside / 1000
    ext = [0, r.nx * cs, 0, r.ny * cs]
    xk, yk = np.arange(r.nx) * cs, np.arange(r.ny) * cs
    th = np.clip(r.thickness(), 0, None)
    tot = th.sum(0)
    rgb = source_colours(r)
    mean = (rgb * th[..., None]).sum(0) / np.maximum(tot, 1e-6)[..., None]
    mean[tot < 0.2] = 1.0
    wells = [read_las(p) for p in sorted(glob.glob(os.path.join(folder,
                                                                '*.las')))]
    print('  provenance (thickness-weighted parts of the deposit)')
    for i, t in enumerate(r.sources):
        part = (th * r.prov[1:, i]).sum(0) / np.maximum(tot, 1e-6)
        big = tot > 1
        main = (part > 0.5) & big
        print(f'    {t:12s} main source over {main.sum() * cs * cs:.1f} km2'
              + (f', max part {part[big].max():.2f}' if big.any() else ''))
    for well, x, y, c in wells:
        keys = [k for k in c if isinstance(c[k], np.ndarray) and
                k.startswith('PROV_')]
        ok = np.isfinite(c['VP'])
        if not keys or not ok.any():
            continue
        s = sum(c[k][ok] for k in keys)
        print(f'    well {well}: {c["BASE"]:.1f} m; ' + ', '.join(
            f'{k[5:].lower()} {np.mean(c[k][ok]) * 100:.0f} %'
            for k in keys) + f' (curves sum to 1 within '
            f'{np.abs(s - 1).max():.1e})')

    ysec, xsec = SECTIONS.get(name, (5.0, 8.0))
    iy = min(int(round(ysec / cs)), r.ny - 1)
    ix = min(int(round(xsec / cs)), r.nx - 1)
    fig = plt.figure(figsize=(14, 9.5))
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1])
    a = fig.add_subplot(gs[0, 0])
    a.imshow(np.transpose(mean, (1, 0, 2)), origin='lower', extent=ext,
             aspect='equal')
    a.contour(xk, yk, r.abs_top[-1].T, [r.sea[-1]], colors='k',
              linewidths=1.0)
    a.axhline(ysec, color='k', lw=0.8, ls='--')
    a.axvline(xsec, color='k', lw=0.8, ls='--')
    for well, x, y, c in wells:
        a.plot(x / 1000, y / 1000, 'm^', ms=7)
        a.text(x / 1000, y / 1000, ' ' + well, color='m', fontsize=7)
    a.set_title('Source of the deposit (thickness-weighted)')
    a.legend(handles=[Patch(color=SOURCE_COLORS[i % len(SOURCE_COLORS)],
                            label=t) for i, t in enumerate(r.sources)],
             loc='upper right', fontsize=7)
    a = fig.add_subplot(gs[0, 1:])
    _section(a, r, xk, r.surf[:, :, iy], rgb[:, :, iy],
             f'West-east section at y = {ysec:g} km, coloured by source')
    a = fig.add_subplot(gs[1, :2])
    _section(a, r, yk, r.surf[:, ix, :], rgb[:, ix, :],
             f'South-north section at x = {xsec:g} km, coloured by source')
    a = fig.add_subplot(gs[1, 2])
    for j, (well, x, y, c) in enumerate(wells):
        keys = [k for k in c if isinstance(c[k], np.ndarray) and
                k.startswith('PROV_')]
        ok = np.isfinite(c['VP'])
        left = np.full(ok.sum(), float(j))
        for k in keys:
            i = r.sources.index(k[5:].lower()) if k[5:].lower() in \
                r.sources else 0
            a.fill_betweenx(c['DEPT'][ok], left, left + c[k][ok] * 0.9,
                            color=SOURCE_COLORS[i % len(SOURCE_COLORS)],
                            step='mid', lw=0)
            left = left + c[k][ok] * 0.9
        a.text(j + 0.45, 0, well, ha='center', va='bottom', fontsize=8)
    a.invert_yaxis()
    a.set_xticks([])
    a.set_ylabel('depth below the final surface (m)')
    a.set_title('Source logs of the wells (PROV_ curves)')
    title = open(os.path.join(HERE, name, 'run.toml')).readline()[2:].strip()
    fig.suptitle(f'{name}: {title}', fontsize=13)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


# ------------------------------------------------------------- ensembles

# Short names of ensemble parameters for the figures
PARAM_LABELS = {
    'channel[1].sources[1][5]': 'sand supply (m3/s)',
    'tectonics[1].factor': 'subsidence factor (m/ka)',
    'time.sealevel_curve[2][2]': 'sea level at the end (m)',
    'dispersion[1].factor': 'dispersion (m2/ka)',
}


# ------------------------------------------------------------- facies

FACIES_COLORS = [(0.95, 0.75, 0.10), (0.55, 0.75, 0.35), (0.95, 0.50, 0.15),
                 (0.70, 0.60, 0.45), (0.85, 0.25, 0.20), (0.45, 0.50, 0.60),
                 (0.40, 0.75, 0.85), (0.60, 0.35, 0.70), (0.30, 0.55, 0.30),
                 (0.80, 0.80, 0.80)]


def facies_classes(name):
    """[[facies]] tables of the run file of an example"""
    import tomllib
    with open(os.path.join(HERE, name, 'run.toml'), 'rb') as f:
        t = tomllib.load(f).get('facies', [])
    return [t] if isinstance(t, dict) else t


def facies_class(classes, frac, depth, thick):
    """Class (from 1; 0: none) of deposits with the parts frac (nsed, ...)
    of the grain classes, water depth and thickness"""
    out = np.zeros(depth.shape, int)
    for i, c in reversed(list(enumerate(classes))):
        ok = np.ones(depth.shape, bool)
        if 'water_depth' in c:
            ok &= (depth >= c['water_depth'][0]) & \
                (depth <= c['water_depth'][1])
        if 'thickness' in c:
            ok &= (thick >= c['thickness'][0]) & (thick <= c['thickness'][1])
        if 'fraction' in c:
            f = sum(frac[k - 1] for k in c['sediments'])
            ok &= (f >= c['fraction'][0]) & (f <= c['fraction'][1])
        out[ok] = i + 1
    return out


def net_bodies(surf, net):
    """Join net layers (net (n-1, nx, ny); layer k between surf[k] and
    surf[k + 1]) as the simulator does: up a column across empty layers, and
    across neighbouring columns where they overlap in elevation. Return
    the volume per node of each body (m), largest first, and the body
    (rank from 1; 0: not net) of every layer"""
    lo, hi = surf[:-1], surf[1:]
    full = hi - lo > 1e-4
    net = net & full
    nk, nx, ny = net.shape
    parent = np.arange(nk * nx * ny)

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def unite(a, b):
        a, b = find(a), find(b)
        if a != b:
            parent[max(a, b)] = min(a, b)

    def cell(k, x, y):
        return (k * nx + x) * ny + y
    for x in range(nx):
        for y in range(ny):
            ks = np.nonzero(full[:, x, y])[0]
            for a, b in zip(ks[:-1], ks[1:]):
                if net[a, x, y] and net[b, x, y]:
                    unite(cell(a, x, y), cell(b, x, y))
    for x in range(nx):
        for y in range(ny):
            pa = np.nonzero(net[:, x, y])[0]
            if not len(pa):
                continue
            for x2, y2 in ((x + 1, y), (x, y + 1)):
                if x2 >= nx or y2 >= ny:
                    continue
                pb = np.nonzero(net[:, x2, y2])[0]
                i = j = 0
                while i < len(pa) and j < len(pb):
                    p, q = pa[i], pb[j]
                    if min(hi[p, x, y], hi[q, x2, y2]) > \
                            max(lo[p, x, y], lo[q, x2, y2]):
                        unite(cell(p, x, y), cell(q, x2, y2))
                    if hi[p, x, y] < hi[q, x2, y2]:
                        i += 1
                    else:
                        j += 1
    cells = np.nonzero(net.ravel())[0]
    roots = np.array([find(c) for c in cells])
    th = (hi - lo).ravel()[cells]
    ids, inv = np.unique(roots, return_inverse=True)
    vol = np.bincount(inv, th)
    order = np.argsort(-vol, kind='stable')
    rank = np.empty(len(ids), int)
    rank[order] = np.arange(1, len(ids) + 1)
    body = np.zeros(nk * nx * ny, int)
    body[cells] = rank[inv]
    return vol[order], body.reshape(nk, nx, ny)


def facies_report(r, name, folder, path):
    """Facies of the deposit: the classes checked from the grain fractions
    and water depths, net-to-gross and the net bodies checked by a second
    count, maps, sections by facies and by body, and the facies logs of
    the synthetic wells"""
    import glob
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    classes = facies_classes(name)
    names = [c['name'] for c in classes]
    isnet = np.array([False] + [bool(c.get('net', False)) for c in classes])
    cs = r.cellside / 1000
    area = r.cellside ** 2
    ext = [0, r.nx * cs, 0, r.ny * cs]
    xk, yk = np.arange(r.nx) * cs, np.arange(r.ny) * cs
    th = np.clip(r.thickness(), 0, None)
    fac = r.facies[1:].round().astype(int)            # (n-1, nx, ny)

    # Classes again from the SED maps, water depth and the rise of the
    # surface in the step (the thickness of the step's deposit)
    same = total = 0
    for k in range(1, len(r.steps)):
        dep = fac[k - 1] > 0
        if not dep.any():
            continue
        depth = r.sea[k] - r.abs_top[k]
        rise = r.steps[k]['top'] - r.steps[k - 1]['top']
        c = facies_class(classes, r.frac[k], depth, rise)
        same += (c[dep] == fac[k - 1][dep]).sum()
        total += dep.sum()
    gross = th.sum()
    vols = [(th * (fac == i)).sum() for i in range(len(classes) + 1)]
    netv = sum(v for i, v in enumerate(vols) if isnet[i])
    print('  facies (thickness-weighted, from the FACIES maps of each step)')
    for i, v in enumerate(vols):
        if i == 0 and v <= 0:
            continue
        print(f'    {"(none)" if i == 0 else names[i - 1]:20s} '
              f'{v * area / 1e9:.4f} km3  {v / max(gross, 1e-9):.3f}'
              + ('  net' if isnet[i] else ''))
    print(f'    classes again from the SED maps and water depth: '
          f'{same / max(total, 1) * 100:.1f} % of {total} deposits agree '
          '(SED is the top layer of the step, the class is of all the '
          'layers it added)')
    netmap = (th * isnet[fac]).sum(0)
    print(f'    net from the FACIES maps {netv * area / 1e9:.4f} km3, '
          f'net-to-gross {netv / max(gross, 1e-9):.3f}; NET_THICKNESS '
          f'{r.net.sum() * area / 1e9:.4f} km3: within '
          f'{abs(netv - r.net.sum()) / max(r.net.sum(), 1e-9) * 100:.1f} % '
          '(nodes cut and filled within a step differ)')
    vol, body = net_bodies(r.surf, isnet[fac])
    if len(vol):
        print(f'    net bodies counted again: {len(vol)}, the largest '
              f'{vol[0] * area / 1e9:.4f} km3 ({vol[0] / vol.sum():.3f} of '
              'the net)')
    if r.body is not None:
        same_body = ((body == 1) == (r.body == 1))[th > 1e-4].mean()
        print(f'    largest body: same layers as NET_BODY at '
              f'{same_body * 100:.1f} % of the layers')
    wells = [read_las(p) for p in sorted(glob.glob(os.path.join(folder,
                                                                '*.las')))]
    for well, x, y, c in wells:
        if 'FACIES' not in c:
            continue
        ok = np.isfinite(c['VP'])
        f = c['FACIES'][ok].round().astype(int)
        parts = [(names[i - 1], (f == i).mean()) for i in range(1,
                                                                 len(names) + 1)]
        print(f'    well {well}: {c["BASE"]:.1f} m; ' + ', '.join(
            f'{n} {p * 100:.0f} %' for n, p in parts if p > 0))

    colours = np.array([(1.0, 1.0, 1.0)] + [FACIES_COLORS[i % len(
        FACIES_COLORS)] for i in range(len(names))])
    ysec, xsec = SECTIONS.get(name, (5.0, 8.0))
    iy = min(int(round(ysec / cs)), r.ny - 1)
    fig = plt.figure(figsize=(14, 12))
    gs = fig.add_gridspec(3, 3, height_ratios=[1, 0.8, 0.8])
    for j, (m, t, cmap) in enumerate((
            (r.ntg, 'Net-to-gross (NET_TO_GROSS)', 'YlOrBr'),
            (r.connected, 'Part of the net in the largest body '
             '(CONNECTED_FRACTION)', 'viridis'))):
        a = fig.add_subplot(gs[0, j])
        im = a.imshow(np.where(th.sum(0) > 0.2, m, np.nan).T, origin='lower',
                      extent=ext, aspect='equal', cmap=cmap, vmin=0, vmax=1)
        fig.colorbar(im, ax=a, shrink=0.8)
        a.contour(xk, yk, r.abs_top[-1].T, [r.sea[-1]], colors='b',
                  linewidths=1.0)
        a.axhline(ysec, color='k', lw=0.8, ls='--')
        for well, x, y, c in wells:
            a.plot(x / 1000, y / 1000, 'm^', ms=7)
            a.text(x / 1000, y / 1000, ' ' + well, color='m', fontsize=7)
        a.set_title(t, fontsize=10)
    a = fig.add_subplot(gs[0, 2])
    for j, (well, x, y, c) in enumerate(wells):
        if 'FACIES' not in c:
            continue
        ok = np.isfinite(c['VP'])
        f = c['FACIES'][ok].round().astype(int)
        d = c['DEPT'][ok]
        for i in range(1, len(names) + 1):
            a.fill_betweenx(d, j, j + 0.8, where=f == i, color=colours[i],
                            step='mid', lw=0)
        a.text(j + 0.4, 0, well, ha='center', va='bottom', fontsize=8)
    a.invert_yaxis()
    a.set_xticks([])
    a.set_ylabel('depth below the final surface (m)')
    a.set_title('Facies logs of the wells (FACIES curves)', fontsize=10)
    a = fig.add_subplot(gs[1, :])
    col = colours[fac]
    _section(a, r, xk, r.surf[:, :, iy], col[:, :, iy],
             f'West-east section at y = {ysec:g} km, coloured by facies')
    a.legend(handles=[Patch(color=colours[i + 1], label=n + (' (net)' if
                                                            isnet[i + 1]
                                                            else ''))
                      for i, n in enumerate(names)], loc='lower left',
             fontsize=7, ncol=3)
    a = fig.add_subplot(gs[2, :])
    b = r.body if r.body is not None else body
    bc = np.where((b == 1)[..., None], np.array([0.85, 0.15, 0.15]),
                  np.where((b > 1)[..., None], np.array([0.95, 0.70, 0.30]),
                           np.array([0.85, 0.85, 0.85])))
    _section(a, r, xk, r.surf[:, :, iy], bc[:, :, iy],
             f'West-east section at y = {ysec:g} km: the largest net body '
             '(red), other net bodies (orange)')
    title = open(os.path.join(HERE, name, 'run.toml')).readline()[2:].strip()
    fig.suptitle(f'{name}: {title}', fontsize=13)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)




def read_csv(path):
    with open(path) as f:
        rows = [line.rstrip('\n').split(',') for line in f if line.strip()]
    return rows[0], rows[1:]


def ensemble_report(name, folder, path):
    """Print the sensitivity ranking of an ensemble and draw its figure:
    mu* (or the rank correlation) of every measure and parameter, and each
    of the first two measures against its most influential parameter"""
    head, rows = read_csv(os.path.join(folder, 'members.csv'))
    shead, srows = read_csv(os.path.join(folder, 'sensitivity.csv'))
    ok = [r for r in rows if r[1] == 'ok']
    params = [h for h in head[2:] if any(h == s[1] for s in srows)]
    meas = [h for h in head[2 + len(params):]]
    morris = shead[2] == 'mu_star'
    val = {(s[0], s[1]): float(s[2]) for s in srows}
    print(f'  members: {len(rows)} ({len(rows) - len(ok)} failed), '
          f'{"Morris mu* per whole range" if morris else "Spearman rho"}')
    top = {}
    for m in meas:
        order = sorted(params, key=lambda p: -abs(val[(m, p)]))
        top[m] = order
        print(f'  {m:20s} ' + ', '.join(
            f'{PARAM_LABELS.get(p, p)} {val[(m, p)]:.3g}' for p in order))
    col = {h: i for i, h in enumerate(head)}

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(16, 5.2),
                           gridspec_kw={'width_ratios': [1.3, 1, 1]})
    a = ax[0]
    grid = np.array([[abs(val[(m, p)]) for p in params] for m in meas])
    norm = grid / np.maximum(grid.max(axis=1, keepdims=True), 1e-12)
    a.imshow(norm, cmap='Blues', vmin=0, vmax=1, aspect='auto')
    for i in range(len(meas)):
        for j in range(len(params)):
            a.text(j, i, f'{grid[i, j]:.3g}', ha='center', va='center',
                   color='w' if norm[i, j] > 0.6 else 'k', fontsize=9)
    a.set_xticks(range(len(params)))
    a.set_xticklabels([PARAM_LABELS.get(p, p) for p in params],
                      rotation=25, ha='right', fontsize=8)
    a.set_yticks(range(len(meas)))
    a.set_yticklabels(meas, fontsize=8)
    a.set_title(('Morris mu* (measure units per whole range)' if morris else
                 '|Spearman rank correlation|') + '\nshaded per measure')
    for a, m in zip(ax[1:], meas[:2]):
        p, q = top[m][0], top[m][1]
        x = [float(r[col[p]]) for r in ok]
        y = [float(r[col[m]]) for r in ok]
        c = [float(r[col[q]]) for r in ok]
        sc = a.scatter(x, y, c=c, cmap='viridis', s=30, edgecolors='k',
                       linewidths=0.4)
        fig.colorbar(sc, ax=a, label=PARAM_LABELS.get(q, q))
        a.set_xlabel(PARAM_LABELS.get(p, p))
        a.set_ylabel(m)
        a.set_title(f'{m}: most influential parameter')
        a.grid(alpha=0.3)
    fig.suptitle(f'{name}: {len(rows)} members')
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def calibration_report(name, folder, path):
    """Print the best member of a calibration and draw its figure: the
    misfit of the members in order, the members in the plane of two
    parameters, and the fit of the best member to each target"""
    head, rows = read_csv(os.path.join(folder, 'members.csv'))
    _, best = read_csv(os.path.join(folder, 'best.csv'))
    col = {h: i for i, h in enumerate(head)}
    member = next(r[1] for r in best if r[0] == 'member')
    misfit = next(r[2] for r in best if r[0] == 'misfit')
    value = {r[1]: float(r[2]) for r in best if r[0] == 'parameter'}
    params = list(value)
    targets = [r[1:] for r in best if r[0] == 'measure' and r[3] != '']
    print(f'  members: {len(rows)}, best {member}, misfit {misfit}')
    for p in params:
        print(f'  {PARAM_LABELS.get(p, p):34s} {value[p]:g}')
    for r in targets:
        print(f'  {r[0]:34s} {r[1]} (observed {r[2]} +- {r[3]})')
    truth = {}
    try:                      # A twin experiment: the values of the truth
        from make_examples import TRUTH_51
        if name.endswith('delta_calibration'):
            truth = {k: float(v) for k, v in
                     (t.split('=') for t in TRUTH_51)}
    except ImportError:
        pass

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(16, 5.2))
    f = np.array([float(r[col['misfit']]) for r in rows])
    a = ax[0]
    a.semilogy(np.arange(1, len(f) + 1), f, 'o', ms=4, color='0.6',
               label='member')
    a.semilogy(np.arange(1, len(f) + 1), np.minimum.accumulate(f), '-',
               color='C3', label='best so far')
    a.set_xlabel('member (run order)')
    a.set_ylabel('misfit (mean of squared residual / sigma)')
    a.set_title('Nelder-Mead search')
    a.legend()
    a.grid(alpha=0.3)
    a = ax[1]
    px, py = params[0], params[-1]
    x = [float(r[col[px]]) for r in rows]
    y = [float(r[col[py]]) for r in rows]
    sc = a.scatter(x, y, c=np.log10(f), cmap='viridis_r', s=30,
                   edgecolors='k', linewidths=0.4)
    a.plot(x, y, '-', color='0.8', lw=0.5, zorder=0)
    fig.colorbar(sc, ax=a, label='log10 misfit')
    a.plot(value[px], value[py], '*', ms=16, color='C3',
           mec='k', label='best')
    if px in truth and py in truth:
        a.plot(truth[px], truth[py], 'P', ms=13, color='w', mec='k',
               label='truth')
    a.set_xlabel(PARAM_LABELS.get(px, px))
    a.set_ylabel(PARAM_LABELS.get(py, py))
    a.set_title('members')
    a.legend()
    a.grid(alpha=0.3)
    a = ax[2]
    res = [(float(r[1]) - float(r[2])) / float(r[3]) for r in targets]
    a.barh(range(len(res)), res, color=['C0' if abs(v) <= 1 else 'C3'
                                        for v in res])
    a.axvline(0, color='k', lw=0.8)
    for v in (-1, 1):
        a.axvline(v, color='0.5', ls='--', lw=0.8)
    a.set_yticks(range(len(res)))
    a.set_yticklabels([r[0] for r in targets], fontsize=8)
    lim = max(1.5, 1.1 * max(abs(v) for v in res))
    a.set_xlim(-lim, lim)
    a.set_xlabel('(model - observed) / sigma')
    a.set_title('fit of the best member')
    a.grid(alpha=0.3, axis='x')
    lines = [f'{PARAM_LABELS.get(p, p)}: {value[p]:.3g}' +
             (f' (truth {truth[p]:g})' if p in truth else '')
             for p in params]
    fig.suptitle(f'{name}: {len(rows)} members; best ' + '; '.join(lines),
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def checkpoint_report(name, folder):
    """List the checkpoints of a run (output/*.ckpt): step, time, the part
    of the result file written up to them and the size of the state;
    checks the header (FILE_FORMATS.md, checkpoint file)"""
    files = sorted((f for f in os.listdir(folder) if f.endswith('.ckpt')),
                   key=lambda f: int(f.rsplit('_', 1)[1].split('.')[0]))
    result = os.path.getsize(os.path.join(folder, 'result.gridb'))
    print(f'  checkpoints: {len(files)}')
    prev = None
    for f in files:
        path = os.path.join(folder, f)
        with open(path, 'rb') as h:
            head = h.read(60)
        magic, version, fp, step, time, rsize, rhash, ssize, shash = \
            struct.unpack('<8sIQifQQQQ', head)
        ok = (magic == b'SEDARCKP' and version == 1 and
              os.path.getsize(path) == 60 + ssize and rsize <= result)
        grow = '' if prev is None else f', +{(rsize - prev) / 1048576:.2f} MB'
        prev = rsize
        print(f'    {f:16s} step {step:3d} ({time:g} ka): result written '
              f'{rsize / 1048576:.2f} MB ({rsize / result:.0%}{grow}), '
              f'state {ssize / 1048576:.1f} MB, header '
              f'{"ok" if ok else "BAD"}')


def _edge_joined(wet):
    """Nodes of wet joined to the grid edge (through side neighbours)"""
    sea = np.zeros_like(wet)
    sea[0], sea[-1], sea[:, 0], sea[:, -1] = (wet[0], wet[-1], wet[:, 0],
                                              wet[:, -1])
    while True:
        grow = sea.copy()
        grow[1:] |= sea[:-1]
        grow[:-1] |= sea[1:]
        grow[:, 1:] |= sea[:, :-1]
        grow[:, :-1] |= sea[:, 1:]
        grow &= wet
        if (grow == sea).all():
            return sea
        sea = grow


def read_grdecl(path):
    """Keywords of an Eclipse grid file: {name: numpy array} (n*v runs
    expanded; comments and MAPUNITS/GRIDUNIT skipped)"""
    out, name, vals = {}, None, []
    with open(path) as f:
        for line in f:
            line = line.split('--')[0].strip()
            if not line:
                continue
            for tok in line.split():
                if name is None:
                    name, vals = tok, []
                elif tok == '/':
                    if name not in ('MAPUNITS', 'GRIDUNIT'):
                        out[name] = np.array(vals, dtype=float)
                    name = None
                elif name in ('MAPUNITS', 'GRIDUNIT'):
                    continue
                elif '*' in tok:
                    n, v = tok.split('*')
                    vals += [float(v)] * int(n)
                else:
                    try:
                        vals.append(float(tok))
                    except ValueError:             # SPECGRID F
                        pass
    return out


def read_zmap(path):
    """A ZMAP+ grid: (x0, x1, y0, y1, z (nx, ny))"""
    with open(path) as f:
        lines = [ln for ln in f if not ln.startswith('!')]
    head = [ln.strip() for ln in lines[:5]]
    null = float(head[1].split(',')[1])
    nr, nc, x0, x1, y0, y1 = [float(v) for v in head[2].split(',')]
    nr, nc = int(nr), int(nc)
    v = np.array(' '.join(lines[5:]).split(), dtype=float)
    z = v.reshape(nc, nr)[:, ::-1]                 # columns from the north
    z[z == null] = np.nan
    return x0, x1, y0, y1, z


def read_cps(path):
    """A CPS-3 grid: (limits, z (nx, ny))"""
    with open(path) as f:
        lines = f.readlines()
    lim = [float(v) for v in lines[2].split()[1:]]
    nr, nc = [int(v) for v in lines[3].split()[1:]]
    v = np.array(' '.join(lines[6:]).split(), dtype=float)
    z = v.reshape(nr, nc)[::-1].T                  # rows from the north
    return lim, z


def export_report(r, name, folder, path):
    """Reservoir export: reads the corner-point grid, the ZMAP+, CPS-3,
    XYZ and CSV files back and compares them with the result: corner
    depths, active cells, porosity (Athy law again from the grain
    fractions and depths), facies, net and sources; draws a section of
    the grid by porosity and by net, and the top horizon of the ZMAP+"""
    import csv
    import tomllib
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    with open(os.path.join(HERE, name, 'run.toml'), 'rb') as f:
        run = tomllib.load(f)
    g = read_grdecl(os.path.join(folder, 'model.grdecl'))
    nx, ny, nz = [int(v) for v in g['SPECGRID'][:3]]
    n = len(r.steps) - 1
    area = r.cellside ** 2
    print(f'  corner-point grid: {nx} x {ny} x {nz} cells '
          f'({nx * ny * nz} cells; result {r.nx} x {r.ny}, {n} steps)')
    surf = r.surf                                  # (n+1, nx, ny)

    # Corner depths: the mean of the horizon at the nodes around a corner
    pad = np.pad(surf, ((0, 0), (1, 1), (1, 1)), mode='edge')
    cnt = np.pad(np.ones((r.nx, r.ny)), 1)
    s4 = (pad[:, :-1, :-1] * cnt[:-1, :-1] + pad[:, 1:, :-1] * cnt[1:, :-1] +
          pad[:, :-1, 1:] * cnt[:-1, 1:] + pad[:, 1:, 1:] * cnt[1:, 1:])
    c4 = cnt[:-1, :-1] + cnt[1:, :-1] + cnt[:-1, 1:] + cnt[1:, 1:]
    corner = -s4 / c4                              # (n+1, nx+1, ny+1)
    zc = g['ZCORN'].reshape(nz, 2, ny, 2, nx, 2)   # K, face, J, side, I, e
    worst = 0.0
    neg = 0
    for K in range(nz):
        L = nz - K
        for face, h in ((0, L), (1, L - 1)):
            for side in (0, 1):
                for e in (0, 1):
                    want = corner[h][e:e + nx, side:side + ny].T  # (J, I)
                    worst = max(worst, np.abs(zc[K, face, :, side, :, e] -
                                              want).max())
        neg += int((zc[K, 1] < zc[K, 0] - 1e-3).sum())
    print(f'  ZCORN: corner depths within {worst:.4f} m of the mean of the '
          f'horizons around them; {neg} corners with the base above the top')

    th = np.diff(surf, axis=0)                     # (n, nx, ny)
    def cells(key):                                # (n, nx, ny), layer order
        a = g[key].reshape(nz, ny, nx)[::-1]
        return np.transpose(a, (0, 2, 1))
    act = cells('ACTNUM') > 0
    want = th >= 0.01
    vol = (th * act).sum() * area / 1e9
    print(f'  ACTNUM: {act.sum()} active cells, {(act == want).mean():.2%} '
          f'as layers of 1 cm or more; their volume {vol:.4f} km3 of '
          f'{np.clip(th, 0, None).sum() * area / 1e9:.4f} km3 deposited')
    # Bulk volume of the corner-point cells (corner thicknesses)
    cth = (zc[:, 1] - zc[:, 0]).mean(axis=(2, 4))  # (K, J, I)
    print(f'  corner-point bulk volume {cth.sum() * area / 1e9:.4f} km3')

    # Porosity: Athy law of [compaction] over the layer, from the grain
    # fractions of the step's deposit and its depth below the top
    comp = run['compaction']
    phi0 = np.array(comp['porosity'], float)
    c = np.array(comp['decay_length'], float)
    top = surf[-1]
    phi = np.zeros((n, r.nx, r.ny))
    for L in range(1, n + 1):
        a = np.maximum(top - surf[L], 0)
        b = np.maximum(top - surf[L - 1], 0)
        f = r.frac[L]                              # (nsed, nx, ny)
        num = np.zeros((r.nx, r.ny))
        for i in range(len(phi0)):
            d = np.where(b - a > 1e-6, b - a, 1.0)
            p = np.where(b - a > 1e-6, phi0[i] * c[i] / d *
                         (np.exp(-a / c[i]) - np.exp(-b / c[i])),
                         phi0[i] * np.exp(-a / c[i]))
            num += f[i] * p
        tot = f.sum(axis=0)
        phi[L - 1] = np.where(tot > 0, num / np.where(tot > 0, tot, 1), 0)
    poro = cells('PORO')
    dp = np.abs(poro - phi)[act].max()
    pv = (poro * th * act).sum() * area / 1e9
    print(f'  PORO: within {dp:.5f} of the Athy law again; '
          f'{poro[act].min():.3f} to {poro[act].max():.3f}, pore volume '
          f'{pv:.4f} km3 (mean {pv / vol:.3f})')

    # Facies, net and sources against the result
    fac = cells('FACIES')
    same = (fac[act] == r.facies[1:][act].round()).mean()
    ntg = cells('NTG')
    net = (ntg * th * act).sum() * area / 1e9
    body = cells('NETBODY')
    bsame = (body[act] == np.asarray(r.body)[act]).mean()
    print(f'  FACIES as in the result in {same:.2%} of the active cells; '
          f'NTG: net {net:.4f} km3, net-to-gross {net / vol:.3f}; NETBODY '
          f'as NET_BODY in {bsame:.2%}')
    if r.prov is not None:
        dprov = max(np.abs(cells(f'PROV{t + 1}') - r.prov[1:, t])[act].max()
                    for t in range(len(r.sources)))
        print(f'  PROV1..{len(r.sources)} ({", ".join(r.sources)}) within '
              f'{dprov:.5f} of the PROV_ maps')

    # Horizons: ZMAP+, CPS-3 and XYZ
    stem = os.path.join(folder, 'model')
    dz = dc = 0.0
    for k in range(n + 1):
        _, _, _, _, z = read_zmap(os.path.join(
            stem + '_zmap', f'model_{k:04d}.zmap'))
        dz = max(dz, np.abs(z - surf[k]).max())
        _, z = read_cps(os.path.join(stem + '_cps', f'model_{k:04d}.cps'))
        dc = max(dc, np.abs(z - surf[k]).max())
    x0, x1, y0, y1, ztop = read_zmap(stem + '.zmap')
    xyz = np.loadtxt(stem + '.xyz')
    dx = np.abs(xyz[:, 2] - surf[xyz[:, 3].astype(int),
                                 np.rint(xyz[:, 0] / r.cellside).astype(int),
                                 np.rint(xyz[:, 1] / r.cellside).astype(int)]
                ).max()
    print(f'  horizons ({n + 1}): ZMAP+ within {dz:.5f} m, CPS-3 within '
          f'{dc:.5f} m, XYZ within {dx:.5f} m; model.zmap the top '
          f'({np.abs(ztop - surf[-1]).max():.5f} m), extent {x0:g}-{x1:g} '
          f'x {y0:g}-{y1:g} m')
    with open(stem + '.csv') as f:
        rows = list(csv.DictReader(f))
    tcsv = np.zeros((n, r.nx, r.ny))
    pcsv = np.zeros((n, r.nx, r.ny))
    for row in rows:
        L, ix, iy = int(row['layer']), int(row['ix']), int(row['iy'])
        tcsv[L - 1, ix, iy] = float(row['thickness'])
        pcsv[L - 1, ix, iy] = float(row['porosity'])
    print(f'  CSV: {len(rows)} rows, thickness within '
          f'{np.abs(tcsv - th).max():.5f} m, porosity as PORO within '
          f'{np.abs(pcsv - poro)[act].max():.5f}')

    # Figure: section along the sandy river by porosity and by net, top
    sec_y = SECTIONS.get(name, (5.0, 8.0))[0]
    jy = int(round(sec_y * 1000 / r.cellside))
    cs = r.cellside / 1000
    xk = np.arange(r.nx + 1) * cs - cs / 2
    fig, axes = plt.subplots(3, 1, figsize=(11, 11))
    for ax, val, title, cmap, lim in (
            (axes[0], poro, 'PORO (Athy porosity at the final depth)',
             'viridis', (0.2, 0.7)),
            (axes[1], ntg + 0.0, 'NTG (net facies: channel and delta-front '
             'sand)', 'YlOrBr', (0, 1))):
        for L in range(n):
            ztop_c = -zc[nz - 1 - L, 0, jy, 0, :, :].reshape(-1)
            zbot_c = -zc[nz - 1 - L, 1, jy, 0, :, :].reshape(-1)
            xs = np.repeat(xk, 2)[1:-1]
            for I in range(r.nx):
                if not act[L, I, jy]:
                    continue
                xx = [xs[2 * I], xs[2 * I + 1], xs[2 * I + 1], xs[2 * I]]
                yy = [ztop_c[2 * I], ztop_c[2 * I + 1], zbot_c[2 * I + 1],
                      zbot_c[2 * I]]
                v = (val[L, I, jy] - lim[0]) / (lim[1] - lim[0])
                ax.fill(xx, yy, color=plt.get_cmap(cmap)(np.clip(v, 0, 1)),
                        lw=0)
        ax.plot(np.arange(r.nx) * cs, surf[0][:, jy], 'k', lw=0.8)
        ax.plot(np.arange(r.nx) * cs, surf[-1][:, jy], 'k', lw=0.8)
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(*lim))
        fig.colorbar(sm, ax=ax, shrink=0.8)
        ax.set_title(f'{title}, corner-point cells at y = {sec_y:g} km')
        ax.set_xlabel('x (km)')
        ax.set_ylabel('elevation (m)')
        ax.set_xlim(4, 16)
    im = axes[2].imshow(ztop.T, origin='lower', extent=[x0 / 1000,
                        x1 / 1000, y0 / 1000, y1 / 1000], cmap='terrain')
    axes[2].contour(np.arange(r.nx) * cs, np.arange(r.ny) * cs, ztop.T,
                    [0], colors='k', linewidths=0.8)
    axes[2].axhline(sec_y, color='r', lw=0.8)
    fig.colorbar(im, ax=axes[2], shrink=0.8, label='m')
    axes[2].set_title('model.zmap: top horizon (ZMAP+), shoreline 0 m')
    axes[2].set_xlabel('x (km)')
    axes[2].set_ylabel('y (km)')
    fig.suptitle(f'{name}: reservoir export read back')
    fig.tight_layout()
    fig.savefig(path, dpi=90)
    plt.close(fig)



def rain_report(r, name, folder, path):
    """Rain of landformDynamics (LD_RAIN, written when the rain varies):
    the west-east profile of the rain at the end (mean over the rows), its
    peak and the crest of the land, the mean rain on the land and the
    river erosion (LD_EROSION) and deposition (LD_DEPOSITION) summed over
    the run west and east of the crest; draws the surface and rain
    profiles"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    rain, ero, dep = [], [], []
    for k, v in read_gridb(os.path.join(folder, 'result.gridb')):
        if k == 'LD_RAIN':
            rain.append(v)
        elif k == 'LD_EROSION':
            ero.append(v)
        elif k == 'LD_DEPOSITION':
            dep.append(v)
    cs = r.cellside
    x = (np.arange(r.nx) + 0.5) * cs / 1000.0
    top0, top1 = r.abs_top[0], r.abs_top[-1]
    p0, p1 = top0.mean(1), top1.mean(1)
    rp = rain[-1].mean(1)
    ic = int(np.argmax(p1))
    west = (x < x[ic])[:, None]
    east = ~west
    land = top1 > r.steps[-1]['sea']
    vol = cs * cs * 1e-9
    e, d = np.sum(ero, 0), np.sum(dep, 0)
    out = {
        'crest (mean W-E profile)': f'{p0.max():.0f} m to {p1.max():.0f} '
                                    f'm at x {x[ic]:.1f} km',
        'rain peak (end)': f'{rp.max():.2f} m/a at x {x[rp.argmax()]:.1f} '
                           f'km ({x[rp.argmax()] - x[ic]:+.1f} km from the '
                           'crest)',
        'mean rain on land W / E': f'{rain[-1][land & west].mean():.2f} / '
                                   f'{rain[-1][land & east].mean():.2f} m/a',
        'river erosion W / E': f'{(e * west).sum() * vol:.2f} / '
                               f'{(e * east).sum() * vol:.2f} km3',
        'deposition W / E': f'{(d * west).sum() * vol:.2f} / '
                            f'{(d * east).sum() * vol:.2f} km3',
    }
    for k, v in out.items():
        print(f'  {k:34s} {v}')
    fig, ax = plt.subplots(2, 1, figsize=(8, 6), sharex=True)
    ax[0].plot(x, p0, color='0.6', label='start')
    ax[0].plot(x, p1, color='k', label='end')
    ax[0].axhline(r.steps[-1]['sea'], color='tab:blue', lw=0.8)
    ax[0].set_ylabel('surface (m), mean over rows')
    ax[0].legend()
    ax[1].plot(x, rain[1].mean(1), color='0.6', label='first step')  # [0]: start
    ax[1].plot(x, rp, color='tab:blue', label='last step')
    ax[1].set_ylabel('rain (m/a)')
    ax[1].set_xlabel('x (km, west to east)')
    ax[1].legend()
    fig.suptitle(f'{name}: rain and surface, west to east')
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def law_report(r, name, folder, path):
    """Erosion-law blocks (68-74): relief at the end, how near the block
    is to a steady state (lowering over the last 10 steps against the
    uplift), the slope-area relation of the channels (concavity, slope
    against the steady-state slope of the law with Qs = U A) and the
    slope-area figure"""
    import tomllib
    import warnings
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from sedarch.landformDynamics import routing as ro
    from validation.landform_benchmarks import steady_slope

    with open(os.path.join(HERE, name, 'run.toml'), 'rb') as f:
        cfg = tomllib.load(f)
    rv = cfg['landformDynamics']['rivers']
    law = rv.get('law', 'detachment')
    u = cfg['tectonics'][0]['factor'] * 1e-3            # m/a
    dt = cfg['time']['step_duration'] * 1e3             # a
    k = rv.get('erodibility', 0.0)
    m, n = ((-0.25, -0.5) if law == 'saltation' else
            (rv.get('area_exponent', 0.5), rv.get('slope_exponent', 1.0)))
    tops = np.array(r.abs_top, np.float64)
    top = tops[-1]
    nx, ny = top.shape
    cs = r.cellside
    nn = nx * ny
    sea = r.steps[-1]['sea']

    def slope_area(top):
        z = top.ravel(order='F').copy()
        f = ro.fill_surface(z, sea, ro.FIXED, nx, ny)
        rcv = np.empty(nn, np.int64)
        d = np.empty(nn)
        g = np.empty(nn)
        ro.receivers(f, z, sea, ro.FIXED, nx, ny, cs, rcv, d, g)
        a = ro.discharge(ro.stack(f, z, sea), rcv, np.full(nn, cs * cs), nn)
        inner = np.zeros((nx, ny), bool)
        inner[1:-1, 1:-1] = True
        ok = inner.ravel(order='F') & (rcv >= 0)
        slope = np.zeros(nn)
        slope[ok] = (z[ok] - z[rcv[ok]]) / d[ok]
        return a, ok, slope

    a, ok, slope = slope_area(top)
    units = cfg.get('bedrock_unit', [])
    if units:  # detachment: the slope U/(f K) (P A)^-m on each unit
        maps = _step_maps(folder, ['BEDROCK_UNIT_MAP'])['BEDROCK_UNIT_MAP']
        fac = [1.0] + [float(u_['erodibility']) for u_ in units]
        for j in list(range(1, len(fac))) + [0]:
            steps = [i for i, mp in enumerate(maps)
                     if (mp[1:-1, 1:-1] == j).mean() > 0.99]
            if not steps:
                continue
            i = steps[-1]
            aj, okj, sj = slope_area(tops[i + 1])
            ch = okj & (aj >= 10 * cs * cs)
            rat = sj[ch] / (u / (fac[j] * k) * aj[ch] ** -m)
            out_u = (f'{(i + 1) * dt / 1e6:.2f} Ma, relief max '
                     f'{tops[i + 1].max():.0f} m, mean '
                     f'{tops[i + 1][1:-1, 1:-1].mean():.0f} m, '
                     f'S / U/(f K) (P A)^-m median {np.median(rat):.3f}')
            print(f'  {"unit " + str(j) + " (x " + format(fac[j], "g") + ")":38s} {out_u}')
    lower = (tops[-11] - tops[-1])[1:-1, 1:-1].mean() / 10 + u * dt
    out = {'relief at the end': f'max {top.max():.0f} m, mean '
                                f'{top[1:-1, 1:-1].mean():.0f} m',
           'lowering / uplift (last 10 steps)':
               f'{lower / (u * dt):.3f}'}
    ch = ok & (a >= 10 * cs * cs) & (slope > 0)
    theta = -np.polyfit(np.log(a[ch]), np.log(slope[ch]), 1)[0]
    out['concavity (A >= 10 cells)'] = f'{theta:.2f}'
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        for lo, hi in ((2, 9), (10, 39), (40, None)):
            sel = ok & (a >= lo * cs * cs)
            if hi:
                sel &= a <= hi * cs * cs
            ex = steady_slope(law, a[sel], u * (a[sel] - cs * cs), u, k, m,
                              n, rv.get('capacity_coefficient', 5e-5),
                              rv.get('capacity_area_exponent', 1.5),
                              rv.get('width_coefficient', 1.0),
                              rv.get('width_exponent', 0.5))
            rat = (slope[sel] / ex)[np.isfinite(ex)]
            key = f'S / steady S, A {lo}-{hi or ""} cells'
            if rat.size:
                out[key] = (f'median {np.median(rat):.3f} (10-90 %: '
                            f'{np.percentile(rat, 10):.2f}-'
                            f'{np.percentile(rat, 90):.2f}, {rat.size} nodes'
                            + (f'; {sel.sum() - rat.size} with no steady '
                               'state' if rat.size < sel.sum() else '') + ')')
            else:
                out[key] = f'no steady state ({sel.sum()} nodes)'
        aa = np.logspace(np.log10(2 * cs * cs), np.log10(a[ok].max()), 60)
        ex = steady_slope(law, aa, u * (aa - cs * cs), u, k, m, n,
                          rv.get('capacity_coefficient', 5e-5),
                          rv.get('capacity_area_exponent', 1.5),
                          rv.get('width_coefficient', 1.0),
                          rv.get('width_exponent', 0.5))
    for key, v in out.items():
        print(f'  {key:38s} {v}')
    fig, ax = plt.subplots(1, 2, figsize=(10, 4.2))
    im = ax[0].imshow(top.T, origin='lower', cmap='terrain',
                      extent=(0, nx * cs / 1000, 0, ny * cs / 1000))
    fig.colorbar(im, ax=ax[0], label='surface at the end (m)')
    ax[0].set_xlabel('x (km)')
    ax[0].set_ylabel('y (km)')
    sel = ok & (slope > 0)
    ax[1].loglog(a[sel] / 1e6, slope[sel], '.', ms=3, color='0.4',
                 label='nodes')
    good = np.isfinite(ex) & (ex > 0)
    ax[1].loglog(aa[good] / 1e6, ex[good], color='tab:red',
                 label='steady state of the law, Qs = U A')
    ax[1].set_xlabel('drainage area (km2)')
    ax[1].set_ylabel('slope')
    ax[1].legend()
    fig.suptitle(f'{name}: law "{law}"')
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def slope_run(name):
    """True for runs with non-linear creep or hyperpycnal flows"""
    import tomllib
    with open(os.path.join(HERE, name, 'run.toml'), 'rb') as f:
        ld = tomllib.load(f).get('landformDynamics', {})
    return (ld.get('creep', {}).get('limit_slope', 0) > 0 or
            ld.get('offshore', {}).get('plunging_concentration', 0) > 0)


def slope_report(r, name, folder, path):
    """Slopes and gravity flows (76-77). With a limit slope and no
    rivers: the hillslope profile across the middle of the ridge against
    the steady state of the non-linear creep law (Roering et al. 1999,
    eq. 8, with the soil flux U x from the divide), the crest height and
    the lowering against the uplift. With hyperpycnal flows: the deposit
    on the shelf, the slope and the basin floor (zones from the first
    surface: the slope is the sea floor steeper than half its steepest
    gradients, the 95th percentile), the
    volume the flows carried down (from the log) and a section along the
    canyon"""
    import tomllib
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    with open(os.path.join(HERE, name, 'run.toml'), 'rb') as f:
        cfg = tomllib.load(f)
    ld = cfg['landformDynamics']
    tops = np.array(r.abs_top, np.float64)
    nx, ny = tops[0].shape
    cs = r.cellside
    dt = cfg['time']['step_duration'] * 1e3             # a
    if ld.get('offshore', {}).get('plunging_concentration', 0) <= 0:
        cr = ld['creep']
        sc = cr['limit_slope']
        k = cr['land_diffusivity'] * 1e-3               # m2/a
        u = cfg['tectonics'][0]['factor'] * 1e-3        # m/a
        mid = tops[-1][nx // 2]
        h = ny // 2                                     # divide at h - 0.5
        got = (mid[h:-1] - mid[h + 1:]) / cs            # links h..ny-2
        x = (np.arange(h, ny - 1) - (h - 0.5) + 0.5) * cs
        q = u * x
        want = sc * sc * (np.sqrt(k * k + (2 * q / sc) ** 2) - k) / (2 * q)
        lin = q / k
        err = np.abs(got / want - 1)[:-1]               # not the rim link
        rise = (tops[-1][1:-1, 1:-1] - tops[-11][1:-1, 1:-1]).mean() / 10
        print(f'  {"crest (middle profile)":38s} {mid.max():.1f} m; '
              f'steady state {np.sum(want * cs) + mid[-1]:.1f} m '
              f'(linear creep: {np.sum(lin * cs) + mid[-1]:.0f} m)')
        print(f'  {"hillslope gradient / steady state":38s} max error '
              f'{100 * err.max():.2f} % over {err.size} links '
              f'(not the link to the rim)')
        print(f'  {"steepest gradient / limit slope":38s} '
              f'{got[:-1].max():.3f} / {sc:g} = {got[:-1].max() / sc:.3f}')
        print(f'  {"lowering / uplift (last 10 steps)":38s} '
              f'{1 - rise / (u * dt):.3f}')
        fig, ax = plt.subplots(1, 2, figsize=(10, 4.2))
        y = (np.arange(ny) - (h - 0.5)) * cs
        ax[0].plot(y, mid, color='0.3')
        ax[0].set_xlabel('distance from the divide (m)')
        ax[0].set_ylabel('height (m)')
        ax[0].set_title('middle profile at the end')
        ax[1].plot(x, got, '.', color='0.3', label='model')
        ax[1].plot(x, want, color='tab:red',
                   label='steady state, Roering et al. 1999')
        ax[1].plot(x, np.minimum(lin, 1.5 * sc), ':', color='tab:blue',
                   label='steady state, linear creep (cut at 1.5 Sc)')
        ax[1].axhline(sc, color='0.5', lw=0.8, ls='--', label='limit slope')
        ax[1].set_xlabel('distance from the divide (m)')
        ax[1].set_ylabel('hillslope gradient')
        ax[1].legend(fontsize=8)
    else:
        sea = r.steps[-1]['sea']
        z0 = tops[0]
        dep = r.thickness().clip(0).sum(axis=0)     # preserved deposit
        gx = np.gradient(z0, cs, axis=0)
        gy = np.gradient(z0, cs, axis=1)
        g = np.hypot(gx, gy)
        wet = z0 < sea
        slope = wet & (g > 0.5 * np.percentile(g[wet], 95))
        brink = np.median(z0[slope])
        zones = {'land': ~wet, 'shelf': wet & ~slope & (z0 >= brink),
                 'slope': slope, 'basin floor': wet & ~slope & (z0 < brink)}
        a = cs * cs / 1e9
        for key, m in zones.items():
            print(f'  {key:38s} {dep[m].sum() * a:8.1f} km3, mean '
                  f'{dep[m].mean():6.1f} m, max {dep[m].max():6.1f} m '
                  f'({m.sum()} nodes)')
        with open(os.path.join(folder, 'run.log')) as f:
            for line in f:
                if 'hyperpycnal flows carried' in line or \
                        'slope failure moved' in line:
                    print('  ' + line.strip())
        j = int(np.argmin(np.where(zones['shelf'], z0, 0).sum(0)))  # canyon
        fig, ax = plt.subplots(1, 2, figsize=(10, 4.2))
        im = ax[0].imshow(dep.T, origin='lower', cmap='viridis',
                          extent=(0, nx * cs / 1000, 0, ny * cs / 1000))
        fig.colorbar(im, ax=ax[0], label='deposit (m)')
        ax[0].axhline((j + 0.5) * cs / 1000, color='w', lw=0.8)
        ax[0].set_xlabel('x (km)')
        ax[0].set_ylabel('y (km)')
        xs = (np.arange(nx) + 0.5) * cs / 1000
        for t, c in ((0, '0.6'), (len(tops) // 2, 'tab:blue'),
                     (len(tops) - 1, 'tab:red')):
            ax[1].plot(xs, tops[t][:, j], color=c,
                       label=f'{t * dt / 1e6:.1f} Ma')
        ax[1].axhline(sea, color='tab:cyan', lw=0.8)
        ax[1].set_xlabel('x (km)')
        ax[1].set_ylabel('height (m)')
        ax[1].set_title(f'section along the canyon (y {(j + 0.5) * cs / 1000:.1f} km)')
        ax[1].legend(fontsize=8)
    fig.suptitle(name)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)
    print(f'  wrote {os.path.relpath(path, HERE)}')


def budget_report(r, name, folder, path):
    """Grain-class budget ([budget]): reads budget.csv, checks each row
    (the all column is the sum of the classes), the run totals against the
    table at the end of the log and the sum of the processes against the
    volume of each class in the final layers worked out again from the
    result (layer thicknesses times grain fractions); draws the change of
    every process in each step and the cumulative change of each class"""
    import csv
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    with open(os.path.join(folder, 'budget.csv')) as f:
        rows = list(csv.reader(f))
    head, rows = rows[0], rows[1:]
    nc = len(head) - 4
    procs = list(dict.fromkeys(row[2] for row in rows))
    nstep = max(int(row[0]) for row in rows)
    d = {p: np.zeros((nstep, nc)) for p in procs}
    worst = 0.0
    for row in rows:
        v = np.array([float(x) for x in row[3:3 + nc]])
        d[row[2]][int(row[0]) - 1] = v
        worst = max(worst, abs(v.sum() - float(row[-1])))
    print(f'  budget.csv: {len(rows)} rows, {nstep} steps, '
          f'{len(procs)} processes ({", ".join(procs)}), {nc} classes; '
          f'all = sum of the classes within {worst:.3f} m3')
    tot = {p: d[p].sum(axis=0) for p in procs}
    # The table at the end of the log
    log = {}
    with open(os.path.join(folder, 'run.log')) as f:
        lines = f.read().splitlines()
    i0 = next(i for i, ln in enumerate(lines)
              if ln.startswith('Grain-class budget'))
    for ln in lines[i0 + 2:]:
        if not ln.startswith('  '):
            break
        parts = ln.split()
        log[' '.join(parts[:-nc - 1])] = np.array(
            [float(x) for x in parts[-nc - 1:]])
    diff = max(np.abs(tot[p] * 1e-9 - log[p][:nc]).max() for p in procs)
    print(f'  run totals of budget.csv = the log table within {diff:.1e} '
          f'km3')
    names = (r.names + [f'class {k + 1}' for k in range(nc)])[:nc]
    for p in procs:
        print(f'    {p:20s}' + ''.join(f'{v * 1e-9:9.4f}' for v in tot[p]) +
              f'  ({tot[p].sum() * 1e-9:.4f} km3)')
    allsum = sum(tot.values())
    # Final layers from the result: thickness times grain fractions
    th = np.clip(r.thickness(), 0, None)           # (n-1, nx, ny)
    frac = r.frac[1:]                              # (n-1, nsed, nx, ny)
    g = frac.shape[1] // nc
    fr = frac.reshape(frac.shape[0], nc, g, r.nx, r.ny).sum(axis=2)
    fs = fr.sum(axis=1, keepdims=True)
    fr = np.where(fs > 0, fr / np.where(fs > 0, fs, 1), 0)
    vol = (th[:, None] * fr).sum(axis=(0, 2, 3)) * r.cellside ** 2
    print('  sum of the processes against the final layers of the result '
          '(km3):')
    for k in range(nc):
        print(f'    {names[k]:12s} budget {allsum[k] * 1e-9:8.4f}   layers '
              f'{vol[k] * 1e-9:8.4f}   ({(allsum[k] - vol[k]) * 1e-9:+.4f})')
    print(f'    {"all":12s} budget {allsum.sum() * 1e-9:8.4f}   layers '
          f'{vol.sum() * 1e-9:8.4f}   '
          f'({(allsum.sum() - vol.sum()) / vol.sum() * 100:+.2f} %)')
    # Steps where a process took sediment away
    for p in procs:
        neg = np.nonzero(d[p].sum(axis=1) < -1)[0]
        if neg.size:
            print(f'  {p} took sediment away in {neg.size} step(s): '
                  + ', '.join(str(k + 1) for k in neg[:12]))

    t = r.time[1:]
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.2))
    for p in procs:
        if np.abs(d[p]).max() > 0:
            ax[0].plot(t, d[p].sum(axis=1) * 1e-6, marker='.', label=p)
    ax[0].axhline(0, color='0.6', lw=0.6)
    ax[0].set_xlabel('time (ka)')
    ax[0].set_ylabel('change in the step (million m$^3$)')
    ax[0].set_title('every grain class, by process')
    ax[0].legend(fontsize=8)
    cum = np.cumsum(sum(d.values()), axis=0) * 1e-9
    for k in range(nc):
        ax[1].plot(t, cum[:, k], label=names[k])
    ax[1].plot(t, cum.sum(axis=1), color='k', lw=1.5, label='all')
    ax2 = ax[1].twinx()
    ax2.plot(r.time, r.sea, color='tab:blue', ls=':', lw=1)
    ax2.set_ylabel('sea level (m, dotted)')
    ax[1].set_xlabel('time (ka)')
    ax[1].set_ylabel('volume above the basement (km$^3$)')
    ax[1].set_title('cumulative change of each class')
    ax[1].legend(fontsize=8, loc='upper left')
    fig.suptitle(f'{name}: grain-class budget')
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)
    print(f'  wrote {os.path.relpath(path, HERE)}')


def read_lines_file(path):
    """Lines of an interpretation file as SedArch reads them: a CSV with a
    header naming x, y and the line, or X Y [Z] rows separated by blank
    lines, > lines or 999 999 rows; returns [(name, [(x, y), ...])]"""
    lines, cur, header = [], None, None
    xs = ('x', 'easting', 'east', 'x_utm', 'xcoord', 'x_coord')
    ys = ('y', 'northing', 'north', 'y_utm', 'ycoord', 'y_coord')
    ns = ('name', 'fault', 'fault_name', 'id', 'line', 'polyline',
          'segment', 'stick')
    first = True
    for raw in open(path):
        t = raw.strip()
        if not t:
            cur = None
            continue
        if t[0] in '#!':
            continue
        if t[0] == '>':
            cur = [t[1:].strip(), []]
            lines.append(cur)
            continue
        f = [v.strip() for v in (t.replace(';', ',').replace('\t', ',')
                                 .split(',') if any(c in t for c in ',;\t')
                                 else t.split())]
        if first:
            first = False
            try:
                float(f[0])
            except ValueError:
                h = [v.lower().strip('"') for v in f]
                header = (next(i for i, v in enumerate(h) if v in xs),
                          next(i for i, v in enumerate(h) if v in ys),
                          next((i for i, v in enumerate(h) if v in ns), -1))
                continue
        if header:
            x, y = float(f[header[0]]), float(f[header[1]])
            n = f[header[2]].strip('"') if header[2] >= 0 else ''
            if cur is None or (header[2] >= 0 and n != cur[0]):
                cur = [n, []]
                lines.append(cur)
        else:
            x, y = float(f[0]), float(f[1])
            if x == 999.0 and y == 999.0:
                cur = None
                continue
            if cur is None:
                cur = ['', []]
                lines.append(cur)
        if not cur[1] or cur[1][-1] != (x, y):
            cur[1].append((x, y))
    lines = [ln for ln in lines if ln[1]]
    for i, ln in enumerate(lines):
        if not ln[0]:
            ln[0] = str(i + 1)
    return lines


def sequence_report(r, name, folder, path):
    """Shoreline trajectory and systems tracts ([sequence]): reads
    sequence.csv, checks the tract of each step against its relative
    sea-level change and shoreline move (the rules of strat_analysis.py),
    works out the land area of every step again from the result (sea:
    water joined to the grid edge) and the tract maps of the result, and
    compares the tracts with those strat_analysis.py picks from the
    shoreline along a dip section; draws the trajectory and the tracts"""
    import csv
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    try:  # strat_analysis.py of SedArchPostPro (installed, or beside this folder)
        from sedarchpostpro.tools import strat_analysis as sa
    except ImportError:
        pp = os.path.join(os.path.dirname(os.path.dirname(HERE)),
                          'SedArchPostPro_v1')
        if os.path.isdir(pp) and pp not in sys.path:
            sys.path.append(pp)
        try:
            from sedarchpostpro.tools import strat_analysis as sa
        except ImportError:
            try:
                import strat_analysis as sa
            except ImportError:
                sa = None

    with open(os.path.join(folder, 'sequence.csv')) as f:
        rows = list(csv.DictReader(f))
    n = len(rows)
    tr = [row['tract'] for row in rows]
    drsl = np.array([float(row['rel_sea_level_change_m'] or 'nan')
                     for row in rows])
    move = np.array([float(row['shoreline_move_m'] or 'nan') for row in rows])
    land = np.array([float(row['land_area_km2']) for row in rows])
    still = 0.5 * r.cellside
    # The rules, step by step
    prev = last = None
    bad = 0
    for k in range(n):
        if not np.isfinite(drsl[k]):
            t = '-'
        elif drsl[k] < 0:
            t = 'FSST'
        elif move[k] < -still:
            t = 'TST'
        elif move[k] > still:
            t = 'LST' if last == 'FSST' else 'HST'
        else:
            t = prev or 'HST'
        if t in ('FSST', 'TST'):
            last = t
        if t != '-':
            prev = t
        bad += t != tr[k]
    print(f'  sequence.csv: {n} steps; tracts follow the rules from the '
          f'relative sea-level change and the shoreline move in '
          f'{n - bad} of {n}')
    # Land area again from the result
    worst = 0.0
    for k in range(1, len(r.steps)):
        z = r.abs_top[k]
        wet = z < r.sea[k]
        sea = _edge_joined(wet)
        a = (~sea).sum() * r.cellside ** 2 * 1e-6
        worst = max(worst, abs(a - land[k - 1]))
    print(f'  land area of every step = the result (sea joined to the grid '
          f'edge) within {worst:.4f} km2')
    # Maps of the result
    maps = _step_maps(folder, ['SYSTEMS_TRACT'])
    code = {'FSST': 1, 'LST': 2, 'TST': 3, 'HST': 4}
    ok = sum(set(np.unique(m[m > 0]).tolist()) <= {code.get(tr[k], 0)}
             for k, m in enumerate(maps['SYSTEMS_TRACT']))
    th = np.diff(r.surf, axis=0)                   # layers left at the end
    print(f'  SYSTEMS_TRACT maps: {len(maps["SYSTEMS_TRACT"])}, the tract '
          f'of the step wherever it left 1 cm or more in {ok}')
    # strat_analysis.py along the dip section through the middle river
    if sa is None:
        print('  strat_analysis.py (SedArchPostPro) not found: tracts along '
              'the dip section not compared')
    else:
        m = sa.Model(r.cellside, r.time, r.sea, np.array([s['top'] for s in
                                                          r.steps]),
                     tect=np.array(r.cum))
        sec = sa.Section(m)
        st = sa.systems_tracts(m, sec)
        py = st['tract'][1:]
        same = sum(a == b for a, b in zip(py, tr))
        print(f'  strat_analysis.py, shoreline along the dip section through '
              f'the middle: the same tract in {same} of {n} steps')
    vol = {t: 0.0 for t in code}
    for k in range(n):
        if tr[k] in vol:
            vol[tr[k]] += np.clip(th[k], 0, None).sum() * r.cellside ** 2
    print('  deposit left at the end of each tract (km3): ' +
          ', '.join(f'{t} {v * 1e-9:.4f}' for t, v in vol.items()))
    step = float(rows[0]['time_ka']) - r.time[0]
    surf = [(float(row['time_ka']) - step, row['key_surface'])
            for row in rows if row['key_surface']]
    print('  key surfaces (at the base of the step): ' +
          '; '.join(f'{s} at {t:g} ka' for t, s in surf))

    col = {'FSST': (0.85, 0.35, 0.25), 'LST': (0.95, 0.75, 0.25),
           'TST': (0.35, 0.65, 0.35), 'HST': (0.30, 0.50, 0.85)}
    if sa is not None:
        col = {t: sa.TRACT_COLOURS.get(t, c) for t, c in col.items()}
    t = np.array([float(row['time_ka']) for row in rows])
    dt = t[0] - r.time[0]
    fig, ax = plt.subplots(3, 1, figsize=(10, 10),
                           gridspec_kw=dict(height_ratios=[1, 1, 1.6]))
    a = ax[0]
    for k in range(n):
        if tr[k] in col:
            a.axvspan(t[k] - dt, t[k], color=col[tr[k]], alpha=0.35, lw=0)
    a.plot(r.time, r.sea, 'b-', label='sea level')
    a.set_ylabel('sea level (m)')
    b = a.twinx()
    b.plot(t, np.cumsum(np.nan_to_num(move)) * 1e-3, 'k-',
           label='shoreline (cumulative move)')
    b.set_ylabel('shoreline, + basinward (km)')
    a.legend(loc='upper left', fontsize=8)
    b.legend(loc='upper right', fontsize=8)
    a.set_title(f'{name}: shoreline trajectory and systems tracts')
    a = ax[1]
    a.bar(t - dt / 2, move, width=dt * 0.9,
          color=[col.get(x, (0.6, 0.6, 0.6)) for x in tr])
    a.axhline(still, color='k', lw=0.5, ls=':')
    a.axhline(-still, color='k', lw=0.5, ls=':')
    a.set_ylabel('shoreline move in the step (m)')
    a.set_xlabel('time (ka)')
    a.legend(handles=[Patch(color=c, label=x) for x, c in col.items()],
             fontsize=8, ncol=4)
    a = ax[2]
    d = sec.from_land() * 1e-3
    o = np.argsort(d)
    sv = sec.values(r.surf)                        # (n+1, npts)
    for k in range(n):
        if tr[k] in col:
            a.fill_between(d[o], sv[k][o], sv[k + 1][o], color=col[tr[k]],
                           lw=0)
    for k in range(0, n + 1, 5):
        a.plot(d[o], sv[k][o], 'k-', lw=0.3)
    a.plot(d[o], sv[0][o], 'k-', lw=1)
    a.set_xlabel('distance from the landward end (km)')
    a.set_ylabel('elevation (m)')
    a.set_title('dip section through the middle: layers by systems tract',
                fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def import_report(r, name, folder, path):
    """Imported interpretation: reads the fault traces and horizons the run
    file takes from interpretation files (world coordinates), places them
    on the model grid as SedArch does, and checks that the faults moved the
    ground along the traces (the steepest step of the uplift across each
    trace) and that the rock unit at the surface is the one the imported
    base puts there"""
    import tomllib
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from scipy.interpolate import griddata

    root = os.path.dirname(HERE)
    with open(os.path.join(HERE, name, 'run.toml'), 'rb') as f:
        run = tomllib.load(f)
    g = run.get('grid', {})
    cs = g.get('cellside', 100.0)
    x0, y0 = g.get('xorigin', 0.0), g.get('yorigin', 0.0)
    rot = np.radians(g.get('rotation', 0.0))

    def to_model(x, y):
        dx, dy = np.asarray(x) - x0, np.asarray(y) - y0
        return (dx * np.cos(rot) - dy * np.sin(rot),
                dx * np.sin(rot) + dy * np.cos(rot))

    nodes_x = np.arange(r.nx) * cs
    nodes_y = np.arange(r.ny) * cs
    wx = x0 + nodes_x[:, None] * np.cos(rot) + nodes_y[None, :] * np.sin(rot)
    wy = y0 - nodes_x[:, None] * np.sin(rot) + nodes_y[None, :] * np.cos(rot)
    print(f'  grid placed at ({x0:.0f}, {y0:.0f}), turned '
          f'{np.degrees(rot):g} degrees clockwise')
    uplift = r.cum[-1]                              # (nx, ny), m

    def at(mx, my):                                 # bilinear in the grid
        fx = np.clip(mx / cs, 0, r.nx - 1.001)
        fy = np.clip(my / cs, 0, r.ny - 1.001)
        i, j = fx.astype(int), fy.astype(int)
        a, b = fx - i, fy - j
        return (uplift[i, j] * (1 - a) * (1 - b) + uplift[i + 1, j] * a *
                (1 - b) + uplift[i, j + 1] * (1 - a) * b +
                uplift[i + 1, j + 1] * a * b)

    traces = []
    for k, fl in enumerate(run.get('fault', [])):
        t = fl.get('trace')
        if not isinstance(t, dict):
            continue
        lines = read_lines_file(os.path.join(root, t['file']))
        want = str(t.get('name', ''))
        ln = next((v for v in lines if v[0] == want), None) if want else \
            lines[0]
        if ln is None and want.isdigit():
            ln = lines[int(want) - 1]
        pts = np.array(ln[1])
        mx, my = to_model(pts[:, 0], pts[:, 1])
        side = fl.get('hw_side', 1)
        offs, steps = [], np.arange(-800, 801, 10.0)
        for i in range(len(mx) - 1):
            seg = np.hypot(mx[i + 1] - mx[i], my[i + 1] - my[i])
            ux, uy = (mx[i + 1] - mx[i]) / seg, (my[i + 1] - my[i]) / seg
            nx_, ny_ = uy * side, -ux * side        # towards the hanging wall
            for f in np.linspace(0.1, 0.9, 9):
                px, py = mx[i] + f * seg * ux, my[i] + f * seg * uy
                qx, qy = px + steps * nx_, py + steps * ny_
                ok = (qx > cs) & (qx < (r.nx - 2) * cs) & (qy > cs) & \
                    (qy < (r.ny - 2) * cs)
                if not ok.all():
                    continue
                d = np.diff(at(qx, qy))
                offs.append(0.5 * (steps[np.argmin(d)] +
                                   steps[np.argmin(d) + 1]))
        offs = np.abs(np.array(offs))
        traces.append((fl.get('factor', 0), mx, my))
        km = np.hypot(np.diff(mx), np.diff(my)).sum() / 1000
        fname = t['file'].split('/')[-1]
        print(f'  fault {k + 1}: trace "{ln[0]}" of {fname}'
              f' ({len(mx)} points, {km:.2f} km): the uplift steps down '
              f'across the trace '
              f'within {offs.mean():.0f} m on average, at most '
              f'{offs.max():.0f} m ({len(offs)} profiles)')
    for k, u in enumerate(run.get('bedrock_unit', [])):
        b = u.get('base')
        if not isinstance(b, (str, dict)) or (isinstance(b, str) and
                                              b.endswith('.grid')):
            continue
        file = b['file'] if isinstance(b, dict) else b
        zf = b.get('z_factor', 1.0) if isinstance(b, dict) else 1.0
        p = np.array([[float(v) for v in ln.split()[:3]] for ln in
                      open(os.path.join(root, file))
                      if ln.strip() and ln.strip()[0] not in '#!'])
        base = griddata(p[:, :2], p[:, 2] * zf, (wx, wy), method='linear')
        top = r.steps[0]['top']
        unit = r.unit[0]
        above = top > base
        agree = ((unit == k + 1) == above).mean()
        print(f'  bedrock unit {k + 1}: base from {file.split("/")[-1]} '
              f'({len(p)} points, z x {zf:g}): {base.min():.1f} to '
              f'{base.max():.1f} m on the grid; the unit is at the surface '
              f'at the start where the ground is above it at '
              f'{agree * 100:.2f} % of the nodes '
              f'({(unit == k + 1).mean() * 100:.0f} % of the area)')

    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
    ext = [-cs / 2000, (r.nx - 0.5) * cs / 1000, -cs / 2000,
           (r.ny - 0.5) * cs / 1000]
    im = ax[0].imshow(uplift.T, origin='lower', extent=ext, cmap='RdBu',
                      vmin=-np.abs(uplift).max(), vmax=np.abs(uplift).max())
    for _, mx, my in traces:
        ax[0].plot(mx / 1000, my / 1000, 'k-o', ms=3, lw=1.2)
    fig.colorbar(im, ax=ax[0], label='uplift since the start (m)')
    ax[0].set_title('fault motion and the imported traces')
    im = ax[1].imshow(r.unit[-1].T, origin='lower', extent=ext,
                      cmap='Pastel1', vmin=0, vmax=8)
    th = r.thickness().sum(axis=0)
    ax[1].contour(nodes_x / 1000, nodes_y / 1000, th.T, [1, 5, 10, 20],
                  colors='k', linewidths=0.6)
    for _, mx, my in traces:
        ax[1].plot(mx / 1000, my / 1000, 'k-', lw=1)
    ax[1].set_title('top of the rock at the end (blue: unit 1, pink: '
                    'below all units); deposit 1, 5, 10, 20 m', fontsize=10)
    for a in ax:
        a.set_xlabel('x (km, model)')
        a.set_ylabel('y (km, model)')
        a.set_aspect('equal')
    fig.suptitle(f'{name}: imported interpretation')
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)
    print(f'  wrote {os.path.relpath(path, HERE)}')


def environment_report(r, name, folder, path):
    """Producer communities (78): the composition of the deposit against
    the water depth at the start (5 m bands), each community's volume
    and the band where it is most of the deposit, the succession of the
    column at the deepest node of the middle row where the producers
    made more than the clay (dominant component per
    step, merged), and environment.png (the composition against the
    starting depth and a section along the middle row)"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    labels = ['clay', 'orbitolines', 'corals', 'rudists', 'lime mud']
    nx, ny = r.nx, r.ny
    d0 = -np.array(r.abs_top[0], np.float64)
    thick = np.diff(r.surf, axis=0)                     # (n-1, nx, ny)
    frac = r.frac[1:, :len(labels)]                     # (n-1, 5, nx, ny)
    part = thick[:, None] * frac                        # m per class
    tot = part.sum(axis=0)                              # (5, nx, ny)
    area = r.cellside ** 2
    print('  volume (km3): ' + ', '.join(
        f'{labels[i]} {tot[i].sum() * area * 1e-9:.3f}' for i in range(5)))
    bands = np.arange(0, 80, 5)
    comp = []
    print('  start depth  deposit  ' + '  '.join(f'{x[:6]:>6s}'
                                                for x in labels))
    for lo in bands:
        m = (d0 >= lo) & (d0 < lo + 5)
        if not m.any():
            comp.append(np.zeros(5))
            continue
        c = tot[:, m].sum(axis=1)
        f = c / max(c.sum(), 1e-12)
        comp.append(f)
        print(f'  {lo:3.0f}-{lo + 5:<3.0f} m   {c.sum() / m.sum():6.1f} m  ' +
              '  '.join(f'{100 * v:5.0f}%' for v in f))
    comp = np.array(comp)
    for i in (1, 2, 3):
        b = np.where(comp[:, i] == comp[:, i].max())[0][0]
        print(f'  {labels[i]}: most of the deposit ({100 * comp[b, i]:.0f} '
              f'%) at {bands[b]:.0f}-{bands[b] + 5:.0f} m of water')
    jy = ny // 2
    made = tot[1:4, :, jy].sum(axis=0)
    row = np.where(made > tot[0, :, jy], d0[:, jy], -1.0)
    ix = int(np.argmax(row))
    col = part[:, :, ix, jy]
    seq = []
    for k in range(col.shape[0]):
        t = col[k].sum()
        if t <= 0:
            continue
        dom = int(np.argmax(col[k] * np.array([1, 1, 1, 1, 0])))
        if col[k, dom] < 0.5 * (t - col[k, 4]) and dom != 0:
            dom = 0
        if seq and seq[-1][0] == dom:
            seq[-1][1] += t
        else:
            seq.append([dom, t, r.time[k + 1]])
    print(f'  column at x = {ix * r.cellside / 1000:.1f} km (start depth '
          f'{d0[ix, jy]:.1f} m), base to top: ' + '; '.join(
              f'{labels[d]} {t:.1f} m (from {a:g} ka)' for d, t, a in seq))
    full = np.abs(r.abs_top[-1]) < 1.0
    print(f'  at the end {100 * full.mean():.0f} % of the ramp is within 1 m '
          'of sea level')
    colours_ = [(0.55, 0.30, 0.25), (0.35, 0.65, 0.35), (0.95, 0.55, 0.30),
                (0.30, 0.55, 0.90), (0.85, 0.85, 0.80)]
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
    left = np.zeros(len(bands))
    for i in range(5):
        ax[0].barh(bands + 2.5, comp[:, i], left=left, height=4.5,
                   color=colours_[i], label=labels[i])
        left += comp[:, i]
    ax[0].invert_yaxis()
    ax[0].set_xlabel('share of the deposit')
    ax[0].set_ylabel('water depth at the start (m)')
    ax[0].legend(fontsize=8, loc='lower right')
    x = np.arange(nx) * r.cellside / 1000
    sec = part[:, :, :, jy]                              # (n-1, 5, nx)
    dom = np.argmax(sec[:, :4], axis=1)                  # (n-1, nx)
    dom[sec[:, 1:4].sum(axis=1) < sec[:, 0]] = 0
    lo, hi = r.surf[0, :, jy].min(), r.surf[-1, :, jy].max()
    zs = np.linspace(lo, hi, 400)
    img = np.full((len(zs), nx, 3), 1.0)
    cols = np.array(colours_)
    for i in range(nx):
        k = np.searchsorted(r.surf[:, i, jy], zs) - 1    # layer of each z
        ok = (k >= 0) & (k < dom.shape[0]) & (zs <= r.surf[-1, i, jy])
        img[ok, i] = cols[dom[k[ok], i]]
    ax[1].imshow(img, origin='lower', aspect='auto',
                 extent=(x[0], x[-1], lo, hi))
    ax[1].plot(x, r.surf[0, :, jy], 'k', lw=0.8)
    ax[1].plot(x, r.surf[-1, :, jy], 'k', lw=0.8)
    ax[1].set_xlabel('x (km)')
    ax[1].set_ylabel('m (present frame)')
    ax[1].set_title('section along the middle row (dominant producer)')
    fig.suptitle(name)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def aeolian_report(r, name, folder, path):
    """Wind-blown sediment (80): the sand flux on the plain in the first
    step and the barchan migration it gives (v = 50 Q/W, Duran et al.
    2010, through Kok et al. 2012); the deflation of the plain and its
    lag; the sand blown into the lake and how far its front has moved;
    the loess against the distance downwind (e-folding length against
    L = U 2 eps/w^2) and its accretion rate; and aeolian.png (section
    along the middle row, loess thickness, sand flux of the first step)"""
    import tomllib
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from sedarch.paleoEnvironment.aeolian import stokes_velocity, dust_travel

    with open(os.path.join(HERE, name, 'run.toml'), 'rb') as f:
        cfg = tomllib.load(f)
    a = cfg['paleoEnvironment']['aeolian']
    w = cfg['paleoEnvironment']['wind'][0]
    diam = cfg['sediments']['diameters']
    base = np.array(cfg['sediments']['base_fractions'], np.float64)
    maps = {}
    for k, v in read_gridb(os.path.join(folder, 'result.gridb')):
        if k.startswith('AEOLIAN_'):
            maps.setdefault(k, []).append(np.asarray(v, np.float64))
    cs = r.cellside
    nx, ny = r.nx, r.ny
    x = (np.arange(nx) + 0.5) * cs / 1000.0
    t0, t1 = r.abs_top[0], r.abs_top[-1]
    years = (r.steps[-1]['time'] - r.steps[0]['time']) * 1000.0
    lake = t0 < 0
    west = (t0 > 0) & (x[:, None] < x[lake.any(axis=1)].min())
    q1 = maps['AEOLIAN_FLUX'][1]
    qp = float(np.median(q1[west & (q1 > 0)]))
    print(f'  sand flux on the west plain, step 1: median {qp:.1f} m3/m/a '
          f'(bulk); a barchan 50 m wide would move 50 Q/W = '
          f'{50 * qp / 50:.0f} m/a (30-100 m/a observed)')
    low = t0 - t1
    stripped = west & np.isclose(t1, base[0] * t0, rtol=0.02, atol=0.01)
    print(f'  west plain: lowered {low[west].mean():.2f} m on average (of '
          f'{t0[west].mean():.2f} m above the lake); '
          f'{100 * stripped.sum() / west.sum():.0f} % is stripped to the '
          f'lake level under a granule lag of {base[0]:g} x the stripped '
          f'column (mean lag {t1[stripped].mean():.2f} m)')
    dust = sum(maps['AEOLIAN_DUST'][1:])
    sand_lake = np.where(lake, t1 - t0 - dust, 0.0)
    filled = lake & (t1 >= -0.01)
    j = ny // 2
    row = lake[:, j]
    i0 = int(np.argmax(row))
    i1 = nx - 1 - int(np.argmax(row[::-1]))
    front = i0
    while front <= i1 and t1[front, j] >= -0.01:
        front += 1
    print(f'  lake ({lake.sum() * cs * cs * 1e-6:.0f} km2, '
          f'{-t0[lake].sum() * cs * cs * 1e-9:.2f} km3 of water): '
          f'{sand_lake.sum() * cs * cs * 1e-9:.2f} km3 of wind-blown sand, '
          f'{100 * filled.sum() / lake.sum():.0f} % filled to the water '
          f'level; along the middle row the sand front has moved '
          f'{(front - i0) * cs / 1000:.1f} km of {(i1 - i0 + 1) * cs / 1000:.1f}'
          ' km')
    wd = stokes_velocity(diam[-1] * 1e-3, a.get('grain_density', 2650.0),
                         a.get('air_density', 1.2),
                         a.get('air_viscosity', 1.8e-5))
    L = dust_travel(w['speed'], a['turbulent_exchange'], wd) / 1000.0
    d = dust[:, j]
    on = np.nonzero(d > 1e-6)[0]
    k0 = on[0]
    seg = [k for k in range(k0, min(k0 + int(2 * L * 1000 / cs) + 1, nx))
           if d[k] > 1e-6]
    slope = np.polyfit(x[seg], np.log(d[seg]), 1)[0]
    print(f'  loess: {dust.sum() * cs * cs * 1e-9:.3f} km3; along the '
          f'middle row {d[k0]:.2f} m at {x[k0]:.1f} km falling to '
          f'{d[seg[-1]]:.2f} m at {x[seg[-1]]:.1f} km, e-folding '
          f'{-1 / slope:.1f} km (L = {L:.1f} km for {diam[-1]:g} mm); '
          f'{1000 * d[k0] / years:.2f} mm/a at most, '
          f'{1000 * dust[dust > 1e-6].mean() / years:.3f} mm/a on average '
          '(loess: below 0.3 mm/a over long times, Pye 1995)')
    fig, ax = plt.subplots(3, 1, figsize=(10, 11))
    ax[0].fill_between(x, t0[:, j], t1[:, j], where=t1[:, j] < t0[:, j],
                       color='tan', alpha=0.5, label='deflated')
    ax[0].fill_between(x, t0[:, j], t1[:, j] - d, where=t1[:, j] > t0[:, j],
                       color='gold', label='wind-blown sand')
    ax[0].fill_between(x, t1[:, j] - d, t1[:, j], where=d > 1e-6,
                       color='olive', label='loess (all of it, drawn on '
                       'top)')
    ax[0].plot(x, t0[:, j], 'k-', lw=0.8, label='start')
    ax[0].plot(x, t1[:, j], 'r-', lw=0.8, label=f'after {years / 1000:g} ka')
    ax[0].axhline(0, color='b', lw=0.6)
    ax[0].set_xlabel('km (wind from the west)')
    ax[0].set_ylabel('m')
    ax[0].legend(fontsize=8)
    ax[0].set_title('middle row')
    ext = [0, nx * cs / 1000, 0, ny * cs / 1000]
    im = ax[1].imshow(np.ma.masked_where(dust <= 1e-6, dust).T,
                      origin='lower', extent=ext, cmap='YlOrBr')
    fig.colorbar(im, ax=ax[1], shrink=0.8)
    ax[1].set_title('loess (m)')
    im = ax[2].imshow(q1.T, origin='lower', extent=ext, cmap='viridis')
    fig.colorbar(im, ax=ax[2], shrink=0.8)
    ax[2].set_title('sand flux, step 1 (m3/m/a)')
    fig.tight_layout()
    fig.savefig(path, dpi=90)
    plt.close(fig)


def fields_report(r, name, folder, path):
    """Environment fields (79, 110, 111): volumes of each sediment; the
    deposit, its carbonate share (producers and carbonate factories) and
    the reef share (last producer or first factory) of the carbonate
    against the
    distance from the nearest inflow; the suspended load of the first
    step in the same distance bands; and fields.png (flow speed with
    arrows, suspended load and salinity of the first step, carbonate
    share of the deposit)"""
    import tomllib
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    with open(os.path.join(HERE, name, 'run.toml'), 'rb') as f:
        cfg = tomllib.load(f)
    env = cfg['paleoEnvironment']
    prods = env.get('producer', [])
    mud = env.get('lime_mud_sediment', 0)
    facs = cfg.get('carbonatePlatform', {}).get('factory', [])
    carb = sorted({p['sediment'] for p in prods} | ({mud} if mud else set())
                  | {f.get(k, f['sediment']) for f in facs
                     for k in ('sediment', 'transported_sediment')})
    nsed = len(cfg['sediments']['diameters'])
    names = [f'{d:g} mm' for d in cfg['sediments']['diameters']]
    for p in prods:
        names[p['sediment'] - 1] = p['name']
    if mud:
        names[mud - 1] = 'lime mud'
    for f in facs:
        names[f['sediment'] - 1] = f['name']
    nx, ny = r.nx, r.ny
    cs = r.cellside
    area = cs * cs
    thick = np.diff(r.surf, axis=0)
    part = (thick[:, None] * r.frac[1:, :nsed]).sum(axis=0)   # (ns, nx, ny)
    print('  volume (km3): ' + ', '.join(
        f'{names[k]} {part[k].sum() * area * 1e-9:.2f}' for k in range(nsed)))
    tot = part.sum(axis=0)
    cb = part[[k - 1 for k in carb]].sum(axis=0)
    reef = (part[prods[-1]['sediment'] - 1] if prods else
            part[facs[0]['sediment'] - 1] if facs else np.zeros_like(tot))
    X = np.arange(nx)[:, None] * cs * np.ones((1, ny))
    Y = np.ones((nx, 1)) * np.arange(ny)[None, :] * cs
    dist = np.full((nx, ny), np.inf)
    for f in env.get('inflow', []):
        dist = np.minimum(dist, np.hypot(X - f['x'], Y - f['y']))
    dist /= 1000.0
    maps = {}
    for k, v in read_gridb(os.path.join(folder, 'result.gridb')):
        if k.startswith('ENV_'):
            maps.setdefault(k, []).append(np.asarray(v, np.float64))
    c1 = maps['ENV_SUSPENDED'][1] if 'ENV_SUSPENDED' in maps else None
    sp1 = maps['ENV_FLOW_SPEED'][1] * 86400
    print(f'  flow, step 1: fastest {sp1.max():.1f} m/day, median '
          f'{np.median(sp1[sp1 > 0]):.2f} m/day')
    sea = r.abs_top[-1] < -1.0
    print(f'  at the end {100 * (1 - sea[r.abs_top[0] < 0].mean()):.0f} % '
          'of the bay is within 1 m of sea level')
    bins = [0, 2.5, 5, 10, 20, 40, np.inf]
    print('  from the nearest inflow  deposit  carbonate  reef of the '
          'carbonate  suspended load (step 1)')
    for lo, hi in zip(bins[:-1], bins[1:]):
        m = (dist >= lo) & (dist < hi) & (r.abs_top[0] < 0)
        if not m.any():
            continue
        t = tot[m].sum()
        c = (f'{c1[m].mean():.3f} kg/m3' if c1 is not None else '')
        print(f'  {lo:4g}-{hi:<4g} km  {t / m.sum():7.1f} m  '
              f'{100 * cb[m].sum() / max(t, 1e-12):6.0f} %  '
              f'{100 * reef[m].sum() / max(cb[m].sum(), 1e-12):10.0f} %  '
              f'         {c}')
    fig, ax = plt.subplots(2, 2, figsize=(12, 8))
    ext = (0, (nx - 1) * cs / 1000, 0, (ny - 1) * cs / 1000)
    show = lambda a, v, t, **kw: (a.set_title(t), fig.colorbar(
        a.imshow(v.T, origin='lower', extent=ext, **kw), ax=a, shrink=0.8))
    if 'ENV_FLOW_SPEED' in maps:
        sp = maps['ENV_FLOW_SPEED'][1] * 86400
        show(ax[0, 0], np.ma.masked_where(sp <= 0, sp),
             'flow speed, step 1 (m/day)', cmap='viridis',
             norm=matplotlib.colors.LogNorm())
        k = 6
        vx = maps['ENV_FLOW_X'][1][::k, ::k]
        vy = maps['ENV_FLOW_Y'][1][::k, ::k]
        n = np.maximum(np.hypot(vx, vy), 1e-30)
        ax[0, 0].quiver(X[::k, ::k] / 1000, Y[::k, ::k] / 1000,
                        np.where(n > 1e-12, vx / n, 0),
                        np.where(n > 1e-12, vy / n, 0), scale=40,
                        width=0.002, color='w')
    if c1 is not None:
        show(ax[0, 1], np.ma.masked_where(c1 <= 0, c1),
             'suspended load, step 1 (kg/m3)', cmap='copper_r',
             norm=matplotlib.colors.LogNorm(vmin=max(c1[c1 > 0].min(),
                                                     1e-4)))
    if 'ENV_SALINITY' in maps:
        sl = maps['ENV_SALINITY'][1]
        show(ax[1, 0], np.ma.masked_where(r.abs_top[0] >= 0, sl),
             'salinity, step 1', cmap='Blues')
        print(f'  salinity, step 1: {100 * (sl[r.abs_top[0] < 0] < 1).mean():.0f}'
              ' % of the bay under 1, open sea '
              f'{sl.max():g}')
    share = np.ma.masked_where(tot <= 0.01, cb / np.maximum(tot, 1e-12))
    show(ax[1, 1], share, 'carbonate share of the deposit', cmap='RdYlBu',
         vmin=0, vmax=1)
    for a in ax.ravel():
        for f in env.get('inflow', []):
            a.plot(f['x'] / 1000, f['y'] / 1000, 'rv', ms=6)
        a.set_xlabel('x (km)')
        a.set_ylabel('y (km)')
    fig.suptitle(name)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def _env_classes(r, folder):
    """ENV_CLASS of each step (m, nx, ny) and the matching layer
    thickness and composition"""
    env = np.array(_step_maps(folder, ['ENV_CLASS'])['ENV_CLASS'])
    env = env.round().astype(int)
    m = len(env)
    th = np.maximum(np.diff(r.surf, axis=0), 0.0)[-m:]
    return env, th, r.frac[-m:]


def _mouth_distance(name, nx, ny, cs):
    """Distance (km) from the nearest inflow of the run"""
    import tomllib
    with open(os.path.join(HERE, name, 'run.toml'), 'rb') as f:
        cfg = tomllib.load(f)
    x = (np.arange(nx) * cs)[:, None]
    y = (np.arange(ny) * cs)[None, :]
    return np.min([np.hypot(x - q['x'], y - q['y'])
                   for q in cfg['paleoEnvironment']['inflow']], axis=0) / 1e3


def class_report(r, name, folder, path):
    """Environment classes (81-86): for each class its share of the
    node-steps, its deposit (km3) and mean composition, and the water
    depth of its nodes at the end of the step (5th-95th percentile);
    then the measures of the example: the clastic shutdown against the
    twin run (81, 82: reef and ramp near the mouths), the ramp zonation
    against the wave bases (83), the fetch-limited deflation of the beach
    (84), the sand sheets at the water table (85), the loess downwind
    (86); and classes.png (the classes of the first and last step and a
    section along the middle row coloured by class)"""
    import tomllib
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    from sedarch.paleoEnvironment.classes import NAMES

    with open(os.path.join(HERE, name, 'run.toml'), 'rb') as f:
        cfg = tomllib.load(f)
    cls = cfg['paleoEnvironment']['classes']
    env, th, frac = _env_classes(r, folder)
    m = len(env)
    cs = r.cellside
    nx, ny = r.nx, r.ny
    depth = np.array([np.asarray(r.steps[-m + k]['sea'], np.float64) -
                      r.abs_top[len(r.steps) - m + k] for k in range(m)]) \
        if 'sea' in r.steps[-1] else None
    vol = th * cs * cs
    names = r.names
    print(f'  classes ({m} steps): node-step share, deposit km3, mean '
          'composition (' + ', '.join(names) + '), water depth m (5-95 %)')
    for c in range(1, len(NAMES)):
        on = env == c
        if not on.any():
            continue
        v = vol[on].sum()
        comp = [(frac[:, i][on] * vol[on]).sum() / v if v > 0 else 0.0
                for i in range(frac.shape[1])]
        dtxt = ''
        if depth is not None:
            lo, hi = np.percentile(depth[on], [5, 95])
            dtxt = f'  {lo:7.1f} to {hi:7.1f}'
        print(f'    {NAMES[c]:13s} {on.mean():6.3f} {v * 1e-9:9.4f}  ' +
              ' '.join(f'{x:5.2f}' for x in comp) + dtxt)
    if 'half_graben' in name:
        _shutdown(r, name, env, th, frac, cs)
    if 'community_ramp' in name and depth is not None:
        fw = 8.0 if cls.get('wave_setting') == 'epeiric_basin' else \
            cls.get('fair_weather_wave_base')
        sw = 30.0 if cls.get('wave_setting') == 'epeiric_basin' else \
            cls.get('storm_wave_base')
        e0, d0 = env[0], depth[0]
        for c, lo, hi in ((9, None, fw), (10, fw, sw), (11, sw, None)):
            on = e0 == c
            if on.any():
                print(f'  step 1, {NAMES[c]}: {d0[on].min():.2f} to '
                      f'{d0[on].max():.2f} m (wave bases {fw:g}, {sw:g})')
        lab = ['orbitolines', 'corals', 'rudists']
        for i, l in enumerate(lab):
            v = [(frac[:, i + 1][env == c] * vol[env == c]).sum()
                 for c in range(len(NAMES))]
            t = sum(v)
            if t > 0:
                top = sorted(range(len(NAMES)), key=lambda c: -v[c])[:2]
                print(f'  {l}: ' + ', '.join(
                    f'{100 * v[c] / t:.0f} % {NAMES[c]}' for c in top))
    if 'beach' in name:
        ero = [np.asarray(v, np.float64) for k, v in read_gridb(
            os.path.join(folder, 'result.gridb')) if k == 'AEOLIAN_EROSION']
        t0 = r.abs_top[0]
        swash = int(np.argmax(t0[:, ny // 2] > 0))
        e = np.sum(ero, axis=0).mean(axis=1)
        fc = cfg['paleoEnvironment']['aeolian'].get('critical_fetch', 0)
        k = int(round(fc / cs))
        near = e[swash:swash + k].mean()
        far = e[swash + k:swash + 2 * k].mean()
        print(f'  beach lowered {near:.3f} m within Fc = {fc:g} m of the '
              f'swash line, {far:.3f} m in the next {fc:g} m (ratio '
              f'{near / far if far > 0 else 0:.2f}; sin(pi/2 F/Fc) '
              f'averages {2 / np.pi:.2f} over 0-Fc)')
        land = r.abs_top[-1] - t0
        dune = (env[-1] == 2)
        print(f'  last step: dunes on {dune.mean():.3f} of the grid, '
              f'highest {land.max():.2f} m above the start, the sand front '
              f'{(np.nonzero((land > 0.1).any(axis=1))[0].max() - swash) * cs:.0f} '
              'm from the swash line')
    if 'sand_sea' in name:
        wt = cfg['paleoEnvironment']['aeolian']['water_table_height'] + \
            cfg['time']['sealevel']
        t0 = r.abs_top[0]
        flat = t0 <= wt + 0.01
        for lab, on in (('sand sea', ~flat), ('damp flat', flat)):
            n_d = ((env == 2) & on).sum()
            n_s = ((env == 3) & on).sum()
            print(f'  {lab}: {n_d} dune and {n_s} sand-sheet node-steps; '
                  f'relief at the end {np.ptp(r.abs_top[-1][on]):.2f} m, '
                  f'mean height above the water table '
                  f'{(r.abs_top[-1][on] - wt).mean():.2f} m')
    if 'loess' in name:
        t0 = r.abs_top[0]
        x = (np.arange(nx) + 0.5) * cs / 1e3
        lake = (t0 < 0).any(axis=1)
        east = np.nonzero(lake)[0].max() + 1
        ld = (env == 4)
        dust = [np.asarray(v, np.float64) for k, v in read_gridb(
            os.path.join(folder, 'result.gridb')) if k == 'AEOLIAN_DUST']
        h = np.sum(dust, axis=0).mean(axis=1)
        print(f'  upland (from {x[east]:.1f} km): loess in '
              f'{ld[:, east:].mean():.3f} of its node-steps; thickness '
              + ', '.join(f'{h[i]:.2f} m at {x[i]:.0f} km'
                          for i in range(east, nx, 20)))
        ok = h[east:] > 0
        if ok.sum() > 5:
            xx = x[east:][ok] - x[east]
            b = np.polyfit(xx, np.log(h[east:][ok]), 1)[0]
            print(f'  e-folding length {-1 / b:.1f} km')
    # Figure
    cmap = ListedColormap(['#ffffff', '#c8a165', '#f2d16b', '#f7e7a6',
                           '#d9c08c', '#8fc1e3', '#7fd6c2', '#e3c27f',
                           '#e06b6b', '#9ad18b', '#5fae74', '#3b8f6e',
                           '#5677a8', '#2f3e73'])
    fig, ax = plt.subplots(1, 3, figsize=(16, 5))
    for a, k, lab in ((ax[0], 0, 'first step'), (ax[1], m - 1, 'last step')):
        a.imshow(env[k].T, origin='lower', cmap=cmap, vmin=-0.5,
                 vmax=len(NAMES) - 0.5, interpolation='nearest')
        a.set_title(f'ENV_CLASS, {lab}')
    j = ny // 2
    xs = np.arange(nx) * cs / 1e3
    for k in range(m):
        lo, hi = r.surf[-m + k - 1][:, j], r.surf[-m + k][:, j]
        for i in range(nx):
            if hi[i] > lo[i]:
                ax[2].fill_between([xs[i], xs[i] + cs / 1e3], lo[i], hi[i],
                                   color=cmap(env[k][i, j]), lw=0)
    ax[2].plot(xs, r.abs_top[0][:, j], 'k', lw=0.6)
    ax[2].set_xlabel('km')
    ax[2].set_title('section along the middle row')
    from matplotlib.patches import Patch
    used = sorted(set(np.unique(env)) - {0})
    ax[2].legend([Patch(color=cmap(c)) for c in used],
                 [NAMES[c] for c in used], fontsize=7, loc='best')
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def _shutdown(r, name, env, th, frac, cs):
    """Reef and ramp near the mouths against the twin run"""
    other = name.replace('fan_delta_reef', 'no_clastics') if \
        'fan_delta_reef' in name else name.replace('no_clastics',
                                                   'fan_delta_reef')
    num = int(name[:2]) + (1 if 'fan_delta_reef' in name else -1)
    other = f'{num:02d}_' + other[3:]
    dist = _mouth_distance(name, r.nx, r.ny, cs)
    rows = [(name, r, env, th, frac)]
    res = os.path.join(HERE, other, 'output', 'result.gridb')
    if os.path.exists(res):
        r2 = Result(res)
        e2, t2, f2 = _env_classes(r2, os.path.join(HERE, other, 'output'))
        rows.append((other, r2, e2, t2, f2))
    carb = [3, 4, 5]  # ramp grains, reef framework, lime mud (0-based)
    for band in ((0, 5), (5, 10), (10, 1e9)):
        on = (dist >= band[0]) & (dist < band[1])
        txt = []
        for n_, rr, e, t, f in rows:
            v = t[:, on]
            cv = sum(f[:, i][:, on] * v for i in carb)
            share = cv.sum() / v.sum() if v.sum() > 0 else 0
            reef = (e[:, on] == 8).mean()
            ramp = np.isin(e[:, on], (9, 10)).mean()
            shore = (e[:, on] == 7).mean()
            txt.append(f'{n_[:2]}: carbonate {100 * share:.0f} %, reef '
                       f'{reef:.3f}, inner/mid ramp {ramp:.3f}, shoreface '
                       f'{shore:.3f}')
        hi = f'{band[1]:g}' if band[1] < 1e9 else 'beyond'
        print(f'  {band[0]:g}-{hi} km from a mouth: ' + '; '.join(txt))


def _run_config(name):
    """The run file of an example, read by SedArch (maps included)"""
    from sedarch.config import read_run
    return read_run(os.path.join(HERE, name, 'run.toml'), os.path.dirname(HERE))


def _descent_end(z, i, j):
    """Follow the steepest descent from node (i, j): the column where it
    leaves the south edge, or None if it ends in a pit"""
    nx, ny = z.shape
    while j > 0:
        best, bi, bj = 0.0, -1, -1
        for di in (-1, 0, 1):
            for dj in (-1, 0, 1):
                a, b = i + di, j + dj
                if (di or dj) and 0 <= a < nx and 0 <= b < ny:
                    s = (z[i, j] - z[a, b]) / np.hypot(di, dj)
                    if s > best:
                        best, bi, bj = s, a, b
        if bi < 0:
            return None
        i, j = bi, bj
    return i


# Water-depth windows of the Wheeler diagram (m, + below sea level): the
# six windows of Ding et al. (2019), with the bounds of their code
# (land 10 m and more above sea level, 0-10 m above it, then 0-10, 10-50,
# 50-200, 200-500 and 500-800 m of water)
WHEELER_DEPTHS = [-10, 0, 10, 50, 200, 500, 800]
WHEELER_COLOURS = ['#7cb342', '#bdb76b', '#f4a460', '#f0e68c', '#4fc3c7',
                   '#00897b', '#00695c', '#004d40']


# Automatic trajectory classes of Ding et al. (2019, Fig. 7), Myr
DING_SHORE = [(0, 4, 'DRTC'), (4, 5, 'DTTC'), (5, 10, 'TTC'),
              (10, 13.5, 'DRTC'), (13.5, 15, 'DTTC'), (15, 20, 'TTC'),
              (20, 23, 'DRTC'), (23, 25, 'DTTC'), (25, 30, 'TTC')]
DING_EDGE = [(0, 5.5, 'descending'), (5.5, 6.5, 'ascending'),
             (6.5, 10, 'transgressive'), (10, 13, 'descending'),
             (13, 16.5, 'ascending'), (16.5, 20, 'transgressive'),
             (20, 22.5, 'descending'), (22.5, 25.5, 'ascending'),
             (25.5, 30, 'transgressive')]


def _published(spans, t):
    for a, b, c in spans:
        if a <= t < b:
            return c
    return ''


def _windows(t, win):
    """Index of the window (of win ka) of every time"""
    return np.ceil(np.asarray(t) / win - 1e-9).astype(int)


def _spans(times, classes):
    """[start, end, class] spans of equal classes (times: window ends)"""
    out = []
    prev = None
    for t0, t1, c in zip([0.0] + list(times[:-1]), times, classes):
        if not c:
            prev = None
            continue
        if out and out[-1][2] == c and prev is not None:
            out[-1][1] = t1
        else:
            out.append([t0, t1, c])
        prev = c
    return out


def trajectory_report(r, name, folder, path, window=500.0):
    """Dip sections of [sequence] (89): the shoreline and the shelf edge
    along the first section and their trajectory classes over windows of
    0.5 Myr (Ding et al. 2019 take 0.5 Myr), dA - dS at the shoreline
    summed over each window and the stacking classes, the points, the
    deposit along the section per window, and wheeler.png (the Wheeler
    diagram coloured by the water depth of each step's sediment, with the
    shoreline and the shelf edge; the trajectories; dA - dS)"""
    import csv
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap, BoundaryNorm
    from sedarch.model import sections as sec

    cfg = _run_config(name)
    q = cfg.sequence
    still = float(q.still_move) if q.still_move >= 0 else 0.5 * r.cellside
    rows = [x for x in csv.DictReader(open(cfg.resolve(q.section_file)))
            if x['section'] == '1']

    def col(k):
        return np.array([float(x[k]) if x[k] else np.nan for x in rows])
    t = col('time_ka')
    sea = col('sea_level_m')
    shore = col('shoreline_m')
    edge = col('shelf_edge_m')
    edgez = col('shelf_edge_z_m')
    amins = col('dA_minus_dS_m')
    dep = col('deposit_m2')
    w = _windows(t, window)
    ends = []
    sc, ec, st, wa, wd = [], [], [], [], []
    before = np.nan
    # The first window starts at the end of the first step
    s0, e0, z0, sl0 = shore[0], edge[0], edgez[0], sea[0]
    for k in np.unique(w):
        m = np.nonzero(w == k)[0]
        j = m[-1]
        ends.append(t[j])
        s1, e1, z1, sl1 = shore[j], edge[j], edgez[j], sea[j]
        sc.append(sec.shore_class(s1 - s0, sl1 - sl0, still))
        ec.append(sec.edge_class(e1 - e0, z1 - z0, still))
        a = float(np.nansum(amins[m])) if np.isfinite(amins[m]).any() \
            else np.nan
        st.append(sec.stacking(a, before))
        wa.append(a)
        wd.append(float(np.nansum(dep[m])) / 1e6 / (window / 1000))
        before = a
        s0, e0, z0, sl0 = s1, e1, z1, sl1
    ends = np.array(ends) / 1000.0
    print(f'  section 1: classes over {window / 1000:g} Myr windows '
          f'(a move under {still:g} m is stationary)')
    for label, cl in (('shoreline', sc), ('shelf edge', ec),
                      ('stacking (dA - dS)', st)):
        print(f'  {label}: ' + ', '.join(
            f'{c} {a:g}-{b:g}' for a, b, c in _spans(ends, cl)))
    mid = ends - window / 2000.0
    for label, cl, pub in (('shoreline', sc, DING_SHORE),
                           ('shelf edge', ec, DING_EDGE)):
        n = sum(c == _published(pub, m) for c, m in zip(cl, mid))
        print(f'  {label} class as Ding et al. (2019, Fig. 7) in {n} of '
              f'{len(cl)} windows')
    print('  shoreline (km) every 2.5 Myr: ' + ', '.join(
        f'{x / 1000:.1f}' if np.isfinite(x) else '-'
        for x in shore[(np.round(t) % 2500) == 0]))
    print('  shelf edge (km) every 2.5 Myr: ' + ', '.join(
        f'{x / 1000:.1f}' if np.isfinite(x) else '-'
        for x in edge[(np.round(t) % 2500) == 0]))
    print('  deposit along the section (km2/Myr) per window: ' + ' '.join(
        f'{x:.2f}' for x in wd))
    if q.point_file:
        prow = list(csv.DictReader(open(cfg.resolve(q.point_file))))
        for p in sorted({x['point'] for x in prow}, key=int):
            ps = [x for x in prow if x['point'] == p]
            da = sum(float(x['dA_m']) for x in ps)
            ds = sum(float(x['dS_m']) for x in ps)
            print(f'  point {p} ({float(ps[0]["x_m"]) / 1000:g} km): '
                  f'dA {da:.1f} m, dS {ds:.1f} m in all, water depth '
                  f'{float(ps[0]["water_depth_m"]):.1f} -> '
                  f'{float(ps[-1]["water_depth_m"]):.1f} m')
    # Wheeler diagram of section 1
    wrow = [x for x in csv.DictReader(open(cfg.resolve(q.wheeler_file)))
            if x['section'] == '1']
    steps = sorted({int(x['step']) for x in wrow})
    dist = sorted({float(x['distance_m']) for x in wrow})
    ns, nd = len(steps), len(dist)
    wdep = np.array([float(x['water_depth_m']) for x in wrow]).reshape(ns,
                                                                        nd)
    sed = np.array([float(x['sediment_m']) for x in wrow]).reshape(ns, nd)
    tt = np.array(sorted({float(x['time_ka']) for x in wrow})) / 1000.0
    cls = np.digitize(wdep, WHEELER_DEPTHS).astype(float)
    cls[np.abs(sed) < 1e-3] = np.nan  # hiatus
    ero = sed <= -1e-3
    dkm = np.array(dist) / 1000.0
    fig, ax = plt.subplots(3, 1, figsize=(9, 11), sharex=False,
                           gridspec_kw={'height_ratios': [3, 1.4, 1.4]})
    cmap = ListedColormap(WHEELER_COLOURS)
    norm = BoundaryNorm(np.arange(-0.5, len(WHEELER_COLOURS)), cmap.N)
    shown = np.where(ero, np.nan, cls)
    ax[0].pcolormesh(dkm, tt, shown, cmap=cmap, norm=norm, shading='nearest')
    ax[0].pcolormesh(dkm, tt, np.where(ero, 1.0, np.nan), cmap=ListedColormap(
        ['#9e9e9e']), shading='nearest')
    ax[0].plot(shore / 1000, t / 1000, 'k-', lw=1, label='shoreline')
    ax[0].plot(edge / 1000, t / 1000, 'r.', ms=2, label='shelf edge')
    labels = ['>10 m above sea', '0-10 m above', '0-10 m deep', '10-50 m',
              '50-200 m', '200-500 m', '500-800 m', '>800 m']
    from matplotlib.patches import Patch
    hs = [Patch(color=c, label=lb) for c, lb in zip(WHEELER_COLOURS, labels)]
    hs.append(Patch(color='#9e9e9e', label='erosion'))
    ax[0].legend(handles=hs + ax[0].get_legend_handles_labels()[0],
                 fontsize=7, ncol=3, loc='upper left')
    ax[0].set_ylabel('time (Myr)')
    ax[0].set_xlabel('distance along section 1 (km); white: no sediment')
    ax[0].set_title('Wheeler diagram: water depth of the sediment of each '
                    'step')
    ax[1].plot(t / 1000, shore / 1000, 'k-', label='shoreline')
    ax[1].plot(t / 1000, edge / 1000, 'r.', ms=2, label='shelf edge')
    ax[1].set_ylabel('distance (km)')
    ax[1].legend(fontsize=8)
    ax2 = ax[1].twinx()
    ax2.plot(t / 1000, sea, 'b-', lw=0.8)
    ax2.set_ylabel('sea level (m)', color='b')
    ax[2].bar(ends - window / 2000, wa, width=window / 1000 * 0.9,
              color=['#334fd9' if c == 'R' else '#fc9507' if c == 'PA'
                     else '#0f7002' if c == 'APD' else '#cccccc'
                     for c in st])
    ax[2].axhline(0, color='k', lw=0.5)
    ax[2].set_ylabel('dA - dS at the shoreline\nper window (m)')
    ax[2].set_xlabel('time (Myr); blue R, orange PA, green APD')
    for a in ax[1:]:
        a.set_xlim(0, t[-1] / 1000)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)
    print(f'  wrote {path}')


def offset_report(r, name, folder, path):
    """Strike-slip offset of a drainage net (87): the offset of the
    gullies north of the fault against the slip of the run; for each step
    where the steepest descent from each upstream gully crosses the fault:
    down its own (offset) lower reach, straight across into new ground, or
    into a pit at the fault; against Wallace Creek (Sieh and Jahns 1984);
    and offset.png (the surface at three times and the classes by step)"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    m = _run_config(name).horizontal_motion[0]
    east = np.asarray(m.east, np.float64)
    cs = r.cellside
    nx, ny = r.nx, r.ny
    jf = int(np.argmax((east > 0).any(axis=0)))     # first row moved
    slip = float(east.max())
    rate = slip / float(m.end - m.start)             # m/ka
    t0, t1 = r.abs_top[0], r.abs_top[-1]
    up = min(jf + 20, ny - 1)                          # 400 m north
    dn = max(jf - 5, 0)
    a0 = t0[:, up] - t0[:, up].mean()
    a1 = t1[:, up] - t1[:, up].mean()
    lags = np.arange(-nx // 2, nx // 2)
    cc = [np.dot(a0[max(0, -k):nx - max(0, k)], a1[max(0, k):nx - max(0, -k)])
          for k in lags]
    shift = int(lags[int(np.argmax(cc))]) * cs
    print(f'  slip: {slip:g} m east of the north block in '
          f'{float(m.end - m.start):g} ka ({rate:g} m/ka = {rate:g} mm/a; '
          f'Wallace Creek 33.9 +- 2.9 mm/a); the gullies 400 m north of '
          f'the fault are offset {shift:g} m, those 100 m south '
          f'{int(lags[int(np.argmax([np.dot((t0[:, dn] - t0[:, dn].mean())[max(0, -k):nx - max(0, k)], (t1[:, dn] - t1[:, dn].mean())[max(0, k):nx - max(0, -k)]) for k in lags]))]) * cs:g} m')
    x0s = []
    prof = t0[:, up] - np.convolve(t0[:, up], np.ones(15) / 15, 'same')
    for i in range(7, nx - 7):
        if prof[i] < -1.0 and prof[i] == prof[i - 3:i + 4].min():
            x0s.append(i)
    rows = []
    for k in range(1, len(r.steps)):
        t = float(r.steps[k]['time']) - float(m.start)
        off = rate * min(max(t, 0.0), float(m.end - m.start))
        z = r.abs_top[k]
        cls = ''
        for i0 in x0s:
            i = int(round(i0 + off / cs))
            if i >= nx - 2:
                continue
            e = _descent_end(z, i, up)
            if e is None:
                cls += 'P'
            else:
                cls += 'S' if abs(e - i) < abs(e - i0) else 'O'
        rows.append((t, off, cls))
    print(f'  where each of the {len(x0s)} upstream gullies drains (steepest '
          'descent across the fault; O: down its offset lower reach, '
          'P: into a pit at the fault, S: straight across):')
    for t, off, cls in rows[::4] + ([rows[-1]] if len(rows) % 4 != 1
                                    else []):
        print(f'    {t:5.2f} ka, offset {off:5.0f} m: {cls}')
    first_s = next((t for t, o, c in rows if c and set(c) == {'S'}), None)
    if first_s is not None:
        print(f'  every gully drains straight across from {first_s:g} ka '
              f'({rate * first_s:.0f} m of offset); Wallace Creek kept its '
              'offset channel until about 240 m and cut straight across '
              '3.8 ka ago; the new channel is offset about 130 m '
              '(Sieh and Jahns 1984)')
    fig, ax = plt.subplots(1, 4, figsize=(16, 4.5))
    ext = [0, nx * cs, 0, ny * cs]
    for a, k in zip(ax[:3], (0, len(r.steps) // 2, len(r.steps) - 1)):
        zk = r.abs_top[k] - r.abs_top[k].mean(axis=0)  # relief along x
        im = a.imshow(zk.T, origin='lower', extent=ext, cmap='RdBu_r',
                      vmin=-3, vmax=3, aspect='equal')
        a.axhline(jf * cs, color='k', lw=0.8)
        a.set_title(f'{float(r.steps[k]["time"]):g} ka: relief across the '
                    'slope')
        a.set_xlabel('x (m)')
        fig.colorbar(im, ax=a, shrink=0.7, label='m')
    code = {'O': 0, 'P': 1, 'S': 2}
    grid = np.full((len(rows), len(x0s)), np.nan)
    for q, (t, off, cls) in enumerate(rows):
        for p, c in enumerate(cls):
            grid[q, p] = code[c]
    ax[3].imshow(grid, aspect='auto', origin='lower', cmap='viridis',
                 extent=[0.5, len(x0s) + 0.5, rows[0][0], rows[-1][0]],
                 vmin=0, vmax=2)
    ax[3].set_xlabel('gully (west to east)')
    ax[3].set_ylabel('time (ka)')
    ax[3].set_title('O offset reach / P pit / S straight')
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def plate_of(fl):
    """Rigidity D (N m) and flexural parameter alpha (m) of the plate of
    [flexure] (one elastic thickness)"""
    from sedarch.processes.isostasy import GRAVITY
    D = float(fl.young) * float(fl.te) ** 3 / (
        12 * (1 - float(fl.poisson) ** 2))
    return D, (4 * D / (float(fl.mantle_density) * GRAVITY)) ** 0.25


def line_load_deflection(height, cs, fl):
    """Deflection (m, positive down) of a continuous plate under ground
    `height` (m) high along a section with nodes `cs` (m) apart, uniform
    across the section: the line-load solution summed over the nodes
    (Turcotte and Schubert 2014, eqs 3.130-3.136). fl: the [flexure]
    settings of the run (plate and densities)"""
    from sedarch.processes.isostasy import GRAVITY
    D, alpha = plate_of(fl)
    height = np.asarray(height, np.float64)
    x = np.arange(height.size) * cs
    q = float(fl.sed_density) * GRAVITY * height * cs  # N/m on each node
    u = np.abs(x[:, None] - x[None, :]) / alpha
    return (alpha ** 3 / (8 * D) * np.exp(-u) *
            (np.cos(u) + np.sin(u))) @ q


def foredeep_report(r, name, folder, path):
    """Migrating flexural foredeep (88): the whole deflection along the
    strip (the bend of the starting belt, put in by [[tectonics]], and the
    flexure of the run: ground without bending less the surface) against
    the 2-D line-load solution summed over the whole load (Turcotte and
    Schubert 2014, eqs 3.130-3.136) at several times; the deflection at the
    deformation front, its maximum, the zero crossing and the forebulge
    ahead of the front; the surface low of the foredeep and how fast it
    moves against the thrust velocity; the fill at the front; the highest
    ground behind the belt (a ridge there would be a false rebound) and the
    lowest; the mass budget of the belt; and foredeep.png (deflection and surface
    profiles)"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    cfg = _run_config(name)
    fl = cfg.flexure
    D, alpha = plate_of(fl)
    cs = r.cellside
    nx = r.nx
    x = np.arange(nx) * cs
    w0 = cfg.horizontal_motion[0]
    moved = np.asarray(w0.east, np.float64).mean(axis=1) > 0
    front0 = float(np.argmin(moved)) * cs              # first node not moved
    v = float(np.asarray(w0.east).max()) / float(w0.end - w0.start)  # m/ka

    # rear foot of the starting belt: the node before its rear flank
    start = r.steps[0]['top'].mean(axis=1).astype(np.float64)
    rear0 = (int(np.argmax(start > 0.05 * start.max())) - 1) * cs
    print(f'  plate: Te {float(fl.te) / 1000:g} km, D {D:.2e} N m, flexural parameter '
          f'{alpha / 1000:.1f} km; thrust velocity {v:g} m/ka = {v:g} mm/a')
    print('  time  front | deflection m at the front, max, zero, bulge (km '
          'ahead) : model (2-D solution) | foredeep low')
    lows = []
    keep = []
    rows = []
    for k in range(len(r.steps)):
        tk = float(r.steps[k]['time'])
        if k == 0 or tk % 2000 > 1e-6 and k != len(r.steps) - 1:
            continue
        top = r.steps[k]['top'].mean(axis=1).astype(np.float64)
        z = r.abs_top[k].mean(axis=1).astype(np.float64)
        w = top - z
        wa = line_load_deflection(top, cs, fl)
        front = front0 + v * tk
        i_f = int(round(front / cs))
        iz = i_f + int(np.argmax(w[i_f:] < 0))
        ib = iz + int(np.argmin(w[iz:]))
        izm = i_f + int(np.argmin(z[i_f:]))
        lows.append((tk, x[izm]))
        keep.append((tk, w, wa, z))
        print(f'  {tk / 1000:4.0f} Ma {front / 1000:4.0f} km | {w[i_f]:5.0f} '
              f'({wa[i_f]:5.0f}), {w.max():5.0f} ({wa.max():5.0f}), '
              f'{(x[iz] - front) / 1000:4.0f}, {w[ib]:4.0f} ({wa[ib]:4.0f}) '
              f'at {(x[ib] - front) / 1000:4.0f} | {z[izm]:5.0f} m at '
              f'{(x[izm] - front) / 1000:3.0f} km ahead')
        rear = int(round((rear0 + v * tk) / cs))
        ih = int(np.argmax(z[:rear + 1]))
        err = np.abs(w - wa).max()
        rows.append((tk, err, 100 * err / np.abs(wa).max(), top[i_f],
                     z.max(), x[int(np.argmax(z))], z[ih],
                     (x[rear] - x[ih]) / 1000, x[rear], z[:rear + 1].min()))
    print('  time  largest difference from the 2-D solution | ground laid '
          'at the front | summit | ground behind the rear foot: highest, '
          'lowest')
    for tk, err, share, fill, zm, xm, zh, dh, xr, zl in rows:
        print(f'  {tk / 1000:4.0f} Ma {err:4.1f} m, {share:3.1f} % of its '
              f'maximum | {fill:4.0f} m | {zm:5.0f} m at {xm / 1000:3.0f} km'
              f' | {zh:4.0f} m, {dh:.0f} km behind the foot at '
              f'{xr / 1000:.0f} km, {zl:.0f} m')
    (ta, xa), (tb, xb) = lows[0], lows[-1]
    print(f'  the foredeep low moves {(xb - xa) / 1000:.0f} km in '
          f'{(tb - ta) / 1000:g} Ma: {(xb - xa) / (tb - ta):.1f} mm/a against '
          f'the thrust velocity {v:g} mm/a')
    a0 = float(r.steps[0]['top'].mean(axis=1).sum()) * cs / 1e6
    a1 = float(r.steps[-1]['top'].mean(axis=1).sum()) * cs / 1e6
    print(f'  cross-section of the belt and its debris above the datum: '
          f'{a0:.0f} km2 at the start, {a1:.0f} km2 at the end (the fill '
          'the front overrides leaves the record: the lateral-motion '
          'budget in the log)')
    fig, ax = plt.subplots(2, 1, figsize=(10, 7), sharex=True)
    for tk, w, wa, z in keep:
        ln, = ax[0].plot(x / 1000, -w, label=f'{tk / 1000:g} Ma')
        ax[0].plot(x / 1000, -wa, '--', color=ln.get_color(), lw=0.8)
        ax[1].plot(x / 1000, z, color=ln.get_color())
    ax[0].set_ylabel('deflection (m, up)')
    ax[0].set_title('run (solid) and 2-D line-load solution (dashed)')
    ax[0].legend(fontsize=8, ncol=4)
    ax[1].set_ylabel('surface (m)')
    ax[1].set_xlabel('x (km)')
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)



def _maps_of(folder, keys):
    """All maps of the given keywords in the result, in step order"""
    out = {k: [] for k in keys}
    for k, v in read_gridb(os.path.join(folder, 'result.gridb')):
        if k in out:
            out[k].append(np.asarray(v, np.float64))
    return out


def _step_maps(folder, keys):
    """The maps of the given keywords of the steps only, in step order: the
    first is that of step 1. Results now also hold each map for the starting
    surface (the first TIME); older ones have some of them from step 1 on"""
    out = {k: [] for k in keys}
    layer = -1
    for k, v in read_gridb(os.path.join(folder, 'result.gridb')):
        if k == 'TIME':
            layer += 1
        elif k in out and layer > 0:
            out[k].append(np.asarray(v, np.float64))
    return out


def _patches(on):
    """Labels (1, 2, ...; 0 outside) of the connected cells of a mask, the
    four sides counted"""
    lab = np.zeros(on.shape, np.int64)
    n = 0
    for i0, j0 in zip(*np.nonzero(on)):
        if lab[i0, j0]:
            continue
        n += 1
        lab[i0, j0] = n
        todo = [(i0, j0)]
        while todo:
            i, j = todo.pop()
            for a, b in ((i + 1, j), (i - 1, j), (i, j + 1), (i, j - 1)):
                if 0 <= a < on.shape[0] and 0 <= b < on.shape[1] and \
                        on[a, b] and not lab[a, b]:
                    lab[a, b] = n
                    todo.append((a, b))
    return lab, n


def _quantiles(v, w, q):
    """Quantiles q of the values v with the weights w"""
    o = np.argsort(v)
    c = np.cumsum(w[o])
    return [float(v[o][min(np.searchsorted(c, p * c[-1]), v.size - 1)])
            for p in q]


def fan_delta_measures(r, folder, front=150.0, least=0.5):
    """Numbers of the fan delta (40) at the end of the run. The front is the
    first `front` m of the sea floor from the shore, the slope lies from
    there to 250 m of water, the apron below it. least: thickness (m) from
    which a cell counts as scar, lobe or deposit"""
    cs = r.cellside
    area = cs * cs
    z0 = np.asarray(r.abs_top[0], np.float64)
    z = np.asarray(r.abs_top[-1], np.float64)
    sea = float(r.sea[-1])
    th = np.clip(r.thickness(), 0, None).sum(0)
    ix = np.arange(r.nx)
    out = {'th': th, 'z': z, 'z0': z0}
    # Shore of each row: the last land cell from the west
    land = z >= sea
    shore = np.where(land.all(0), r.nx - 1, np.argmin(land, axis=0) - 1)
    shore0 = np.argmin(z0 >= sea, axis=0) - 1
    out['advance'] = (shore - shore0) * cs
    fed = (shore - shore0) * cs >= 100.0         # rows where the delta grew
    out['fed'] = fed
    n = int(round(front / cs))
    fs, ss, sa, edge = [], [], [], []
    zone = np.full(z.shape, 0)                   # 0 land, 1 front, 2 slope,
    for j in range(r.ny):                        # 3 apron and floor
        d = ix - shore[j]
        zone[(d > 0) & (d <= n), j] = 1
        deep = z[:, j] < sea - 250.0
        zone[(d > n) & ~deep, j] = 2
        zone[(d > n) & deep, j] = 3
        if not fed[j]:
            continue
        s = shore[j]
        fs.append((z[s, j] - z[s + n, j]) / (n * cs))
        edge.append((z[s, j] - z[s + 1, j]) / cs)
        k = s + n
        e = int(np.argmax((ix > k) & deep))
        if e > k:
            ss.append((z[k, j] - z[e, j]) / ((e - k) * cs))
        lobe = np.nonzero((ix > e) & (th[:, j] > least))[0]
        if lobe.size and lobe[-1] > e:
            f = min(lobe[-1], r.nx - 1)
            sa.append((z[e, j] - z[f, j]) / ((f - e) * cs))
    out['zone'] = zone

    def deg(v):
        v = np.degrees(np.arctan(np.array(v))) if len(v) else \
            np.array([np.nan])
        return float(np.mean(v)), float(v.min()), float(v.max())
    out['front'], out['slope'], out['apron'] = deg(fs), deg(ss), deg(sa)
    out['edge'] = deg(edge)
    # Slope of the plain along the river, 0.2 km below the source to the shore
    j = r.ny // 2
    i0 = int(round(300.0 / cs))
    i1 = max(shore[j], i0 + 1)
    out['plain'] = math.degrees(math.atan((z[i0, j] - z[i1, j]) /
                                          ((i1 - i0) * cs)))
    vol = th * area
    out['volume'] = float(vol.sum())
    out['share'] = [float(vol[zone == k].sum() / vol.sum()) for k in range(4)]
    under = (zone == 1) | (zone == 2)
    out['thick'] = {}
    for k, m in (('front', zone == 1), ('slope', zone == 2),
                 ('both', under)):
        t = th[m & (th > least) & fed[None, :]]
        out['thick'][k] = (float(t.mean()), float(np.median(t)),
                           float(t.max())) if t.size else (0.0, 0.0, 0.0)
    # Failures: net change of the failures in each step
    maps = _step_maps(folder, ['SLOPE_FAILURE_MAP'])['SLOPE_FAILURE_MAP']
    each, single, scar, lobe = [], [], [], []
    for m in maps:
        cut = np.clip(-m, 0, None)
        each.append(float(cut.sum()) * area)
        lab, n = _patches(cut > least)
        if n:
            single += list(np.bincount(lab.ravel(),
                                       cut.ravel())[1:] * area)
        scar.append(cut[cut > least])
        lobe.append(m[m > least])
    out['each'] = np.array(each)
    out['single'] = np.array(single)
    out['scar'] = np.concatenate(scar) if scar else np.zeros(0)
    out['lobe'] = np.concatenate(lobe) if lobe else np.zeros(0)
    out['maps'] = maps
    return out


def fan_delta_report(r, name, folder, path):
    """Fan delta collapse (40): slopes, thickness, failures and where the
    sediment lies, against the Meganitis fan delta (Papatheodorou and
    Ferentinos 1997; Lykousis et al. 2009; Beckers et al. 2018), and
    fandelta.png"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    m = fan_delta_measures(r, folder)
    age = float(r.steps[-1]['time']) - float(r.steps[0]['time'])
    adv = m['advance'][m['fed']]
    print(f'  shore: moved seaward on {m["fed"].sum() * r.cellside / 1000:.1f}'
          f' km of the coast, {adv.mean() if adv.size else 0:.0f} m on '
          f'average, at most {m["advance"].max():.0f} m')
    for k, t, v in (('front', 'front (first 150 m)', 14),
                    ('slope', 'slope to 250 m of water', 8),
                    ('apron', 'apron', 2)):
        a, b, c = m[k]
        print(f'  {t:26s} {a:5.1f} degrees ({b:.1f} to {c:.1f}); measured '
              f'{v}')
    a, b, c = m['edge']
    print(f'  {"first cell off the shore":26s} {a:5.1f} degrees ({b:.1f} to '
          f'{c:.1f})')
    print(f'  {"plain along the river":26s} {m["plain"]:5.2f} degrees; '
          'measured 1.1')
    for k, (a, b, c) in m['thick'].items():
        print(f'  thickness, {k:15s} mean {a:.1f}, median {b:.1f}, most '
              f'{c:.1f} m; {a / age:.1f} m/ka')
    print(f'  deposit {m["volume"] / 1e9:.3f} km3: ' + ', '.join(
        f'{t} {100 * s:.0f} %' for t, s in zip(
            ('land', 'front', 'slope', 'apron and floor'), m['share'])))
    if m['each'].size:
        e = m['each']
        s = m['single']
        print('  failed per step (net loss of the scars): '
              f'{e.min():.2g} to {e.max():.2g} m3, median '
              f'{np.median(e):.2g}; {e.sum() / 1e9:.3f} km3 in all, '
              f'{100 * e.sum() / m["volume"]:.0f} % of the deposit')
        if s.size:
            q = np.percentile(s, [10, 50, 90])
            print(f'  single scars: {s.size / e.size:.1f} per step, '
                  f'{s.min():.2g} to {s.max():.2g} m3 (10, 50, 90 %: '
                  f'{q[0]:.2g}, {q[1]:.2g}, {q[2]:.2g})')
            for t, v in (('scars', m['scar']), ('lobes', m['lobe'])):
                q = np.percentile(v, [10, 50, 90])
                w = _quantiles(v, v, [0.5])[0]
                print(f'  {t} deeper than 0.5 m: 10, 50, 90 % of the area '
                      f'{q[0]:.1f}, {q[1]:.1f}, {q[2]:.1f} m, half of the '
                      f'volume above {w:.1f} m, most {v.max():.1f} m')
    cs = r.cellside / 1000
    xk, yk = np.arange(r.nx) * cs, np.arange(r.ny) * cs
    ext = [0, r.nx * cs, 0, r.ny * cs]
    fig, ax = plt.subplots(2, 2, figsize=(13, 9))
    a = ax[0, 0]
    im = a.imshow(m['th'].T, origin='lower', extent=ext, cmap='viridis')
    c = a.contour(xk, yk, m['z'].T, np.arange(-350, 1, 50), colors='w',
                  linewidths=0.7)
    a.clabel(c, fmt='%d', fontsize=7)
    fig.colorbar(im, ax=a, label='m', shrink=0.8)
    a.set_title('Deposit and depth at the end')
    a = ax[0, 1]
    if m['each'].size:
        k = int(np.argmax(m['each']))
        v = max(5.0, float(np.percentile(np.abs(m['maps'][k]), 99.5)))
        im = a.imshow(m['maps'][k].T, origin='lower', extent=ext,
                      cmap='RdBu', vmin=-v, vmax=v)
        a.contour(xk, yk, np.asarray(r.abs_top[k + 1]).T, [r.sea[k + 1]],
                  colors='k', linewidths=0.8)
        fig.colorbar(im, ax=a, label='m (red: scar, blue: lobe)', shrink=0.8)
        a.set_title('Largest failure, at '
                    f'{float(r.steps[k + 1]["time"]):.2f} ka: '
                    f'{m["each"][k] / 1e6:.2f} million m3')
    a.set_xlabel('km')
    a = ax[1, 0]
    j = r.ny // 2
    for k in np.linspace(0, len(r.steps) - 1, 7).round().astype(int):
        a.plot(xk, np.asarray(r.abs_top[k])[:, j], lw=1,
               label=f'{float(r.steps[k]["time"]):g} ka')
    a.legend(fontsize=7)
    a.set_xlabel('km')
    a.set_ylabel('m')
    a.set_title('Surface along the river')
    a = ax[1, 1]
    if m['single'].size:
        a.hist(m['single'], bins=np.logspace(2, 8, 25), color='0.5')
        a.set_xscale('log')
        a.axvspan(4e3, 3e6, color='tab:orange', alpha=0.2,
                  label='1995 failures, 4e3 to 3e6 m3 per site')
        a.legend(fontsize=8)
        a.set_xlabel('volume of a single scar (m3)')
        a.set_ylabel('number')
        a.set_title('Failures of all steps')
    for a in ax[0]:
        a.set_aspect('equal')
        a.set_ylabel('km')
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def wave_front_report(r, name, folder, path):
    """Wave fronts over a shoal and through a breakwater gap (90): the
    energy the waves bring against what they lose (open coast and the
    whole grid), the wave height on the open coast against linear
    shoaling, the depth where the waves break, the focusing behind the shoal,
    the shelter behind the breakwater and the two sides of its gap against
    each other, and the change of the bed; wavefronts.png (wave height,
    dissipated power, change of the bed)"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from sedarch.processes.wave_fronts import celerities, wave_front_source
    m = _step_maps(folder, ['WAVE_HEIGHT', 'WAVE_ERG_MAP'])
    h = m['WAVE_HEIGHT'][0]
    e = m['WAVE_ERG_MAP'][0]
    cs = r.cellside
    z = r.abs_top[0].astype(np.float64)
    nx, ny = z.shape
    rho, g, H0, T = 1025.0, 9.81, 2.0, 8.0
    om = 2 * np.pi / T
    f0 = rho * g * H0 ** 2 / 8 * g / (2 * om)        # deep water, W/m
    row = e.sum(axis=0) * cs                           # W/m per row
    shore = e[int(7000 / cs):].sum(axis=0) * cs       # the shore zone
    focus = e[int(4000 / cs):int(7000 / cs)].sum(axis=0) * cs
    y = np.arange(ny) * cs
    open_ = (y >= 3800) & (y <= 4400)
    print(f'  deep-water swell H {H0:g} m, T {T:g} s: energy flux '
          f'{f0 / 1000:.1f} kW per m of crest')
    print(f'  open coast (4 km north): dissipated {row[open_].mean() / 1000:.1f}'
          f' kW/m; whole grid {e.sum() * cs * cs / 1e6:.1f} MW against '
          f'{f0 * ny * cs / 1e6:.1f} MW coming in')
    j = int(np.argmin(np.abs(y - 4100)))
    d = -z[:, j]
    k, c, cg = (a[:, 0] for a in celerities(np.maximum(d, 1e-6)[:, None],
                                             T))
    out = []
    for dd in (15, 10, 5, 3):
        i = int(np.argmin(np.abs(d - dd)))
        lin = H0 * np.sqrt(g / (2 * om) / cg[i])
        out.append(f'{d[i]:.1f} m {h[i, j]:.2f} ({lin:.2f})')
    print('  open coast H at depth (linear shoaling): ' + ', '.join(out))
    cfg = _run_config(name)
    waves = wave_front_source(z, cs, float(r.sea[0]), 270.0, H0, T,
                              roughness=float(cfg.wave_fronts.roughness))
    q = waves['broken'][:, j]
    ib = int(np.argmax((q >= 0.01) & (d > 0)))
    im = int(np.argmax(waves['dissipation'][:, j]))
    print(f'  open coast: 1 % of the waves break at {d[ib]:.1f} m depth, at '
          f'most {100 * q.max():.0f} % (at {d[int(np.argmax(q))]:.1f} m); the '
          f'most energy is lost at {d[im]:.1f} m (H {waves["height"][im, j]:.2f}'
          ' m)')
    print(f'  energy: came in {waves["came"] / 1e6:.1f} MW, lost in the grid '
          f'{waves["dissipation"].sum() * cs * cs / 1e6:.1f}, left over its '
          f'edges {waves["left"] / 1e6:.1f}')
    shoal = np.abs(y - 6000) <= 500
    lee = (y >= 700) & (y <= 3300)
    side = (np.abs(y - 6000) >= 1000) & (np.abs(y - 6000) <= 1500)
    print('  energy lost (kW/m) between 4 and 7 km east | on the shore '
          'beyond 7 km: open coast '
          f'{focus[open_].mean() / 1000:.1f} | {shore[open_].mean() / 1000:.1f}'
          f'; behind the shoal (6 +- 0.5 km north) '
          f'{focus[shoal].mean() / 1000:.1f} | {shore[shoal].mean() / 1000:.1f}'
          f'; 1-1.5 km either side {focus[side].mean() / 1000:.1f} | '
          f'{shore[side].mean() / 1000:.1f}; at and behind the breakwater '
          f'(0.7-3.3 km north) {focus[lee].mean() / 1000:.1f} | '
          f'{shore[lee].mean() / 1000:.1f}')
    ih = int(4000 / cs) + int(np.argmax(h[int(4000 / cs):, shoal].max(
        axis=1)))
    print(f'  highest H behind the shoal {h[ih:ih + 1, shoal].max():.2f} m, '
          f'{ih * cs / 1000:.2f} km east, {-z[ih, shoal].max():.1f} m deep')
    gx = int(round(5000 / cs))
    gy = int(round(2000 / cs))
    out = []
    for rr in (500, 1000):
        for ang in (0, 30, 60):
            a = np.radians(ang)
            ix = gx + int(round(rr * np.cos(a) / cs))
            iy = gy + int(round(rr * np.sin(a) / cs))
            if ang:
                other = h[ix, 2 * gy - iy]
                out.append(f'{rr} m {ang} deg {h[ix, iy]:.2f} (north) and '
                           f'{other:.2f} (south)')
            else:
                out.append(f'{rr} m {ang} deg {h[ix, iy]:.2f}')
    print(f'  H behind the gap (150 m wide, {h[gx - 1, gy]:.2f} m in front '
          'of it): ' + ', '.join(out))
    behind = (y >= 700) & (y <= 1700) | (y >= 2300) & (y <= 3300)
    print(f'  median H 250-2000 m behind the two walls '
          f'{np.median(h[gx + 5:gx + 41, behind]):.2f} m; in front of them '
          f'{np.median(h[gx - 1, behind]):.2f} m')
    dz = r.abs_top[-1].astype(np.float64) - z
    wall = (z > 0) & (np.abs(np.arange(nx)[:, None] - gx) < 1)
    print(f'  bed change {dz.min():.2f} to {dz.max():.2f} m; the breakwater '
          f'loses {-dz[wall].max():.2f} to {-dz[wall].min():.2f} m, most at '
          f'its ends; {np.abs(dz).sum() * cs * cs / 2:.0f} m3 moved')
    fig, ax = plt.subplots(1, 3, figsize=(18, 5))
    xx = np.arange(nx) * cs / 1000
    yy = y / 1000
    im = ax[0].pcolormesh(xx, yy, h.T, shading='auto', cmap='viridis')
    fig.colorbar(im, ax=ax[0], label='wave height (m)')
    im = ax[1].pcolormesh(xx, yy, np.log10(np.maximum(e, 1e-3)).T,
                          shading='auto', cmap='magma')
    fig.colorbar(im, ax=ax[1], label='log10 dissipated power (W/m2)')
    top = np.abs(dz).max()
    im = ax[2].pcolormesh(xx, yy, dz.T, shading='auto', cmap='RdBu_r',
                          vmin=-top, vmax=top)
    fig.colorbar(im, ax=ax[2], label='change of the bed (m)')
    for a_, t_ in zip(ax, ('wave height', 'dissipated power',
                           'change of the bed over the run')):
        a_.contour(xx, yy, z.T, levels=[-15, -10, -5, 0],
                   colors='k' if a_ is ax[2] else 'w',
                   linewidths=0.5)
        a_.set_xlabel('east (km)')
        a_.set_ylabel('north (km)')
        a_.set_title(t_)
        a_.set_aspect('equal')
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def fuzzy_report(r, name, folder, path):
    """Fuzzy-rule carbonate platform (91): the carbonate grown in the
    first step against the rate of the rules for the fields of that step
    (water depth, wave energy, clastic rate), the mean rate by setting
    over the run, the reef rim of the bank; fuzzy.png (carbonate,
    wave energy, clastic rate)"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from sedarch.processes.fuzzy import infer, slope_degrees
    cfg = _run_config(name)
    m = _maps_of(folder, ['WAVE_ERG_MAP', 'TURBIDITY_MAP'])
    th = np.clip(r.thickness(), 0, None)
    fr = r.frac[1:]
    fs = fr.sum(axis=1, keepdims=True)
    fr = np.where(fs > 0, fr / np.where(fs > 0, fs, 1), 0)
    carb = th * fr[:, 2]
    clas = th * (fr[:, 0] + fr[:, 1])
    z0 = r.abs_top[0].astype(np.float64)
    depth = float(r.sea[1]) - z0
    rules = [(c, t) for _, c, t in cfg.fuzzy_rules]
    rate = infer(cfg.fuzzy_sets, rules, {
        'water_depth': depth, 'slope': slope_degrees(z0, r.cellside),
        'wave_energy': m['WAVE_ERG_MAP'][1],
        'clastic_rate': m['TURBIDITY_MAP'][1]})
    dt = float(r.time[1] - r.time[0])
    kept = np.all(np.diff(r.abs_top, axis=0) >= -1e-6, axis=0)
    clear = np.max(m['TURBIDITY_MAP'][1:], axis=0) < 1e-3
    ok = (clas.sum(axis=0) == 0) & clear & kept & (depth > 1.5)
    err = np.abs(carb[0] - rate * dt)[ok]
    print(f'  first step: carbonate = rule rate x {dt:g} ka at {ok.sum()} '
          f'nodes under water that the river plume never reaches: '
          f'{(err <= 1e-3).sum()} within 1 mm, all within {err.max():.3f} m '
          f'(the wave map is the one written at the end of the step; rates '
          f'{rate[ok].min():.3f} to {rate[ok].max():.3f} m/ka)')
    erg = np.mean(m['WAVE_ERG_MAP'][1:], axis=0)
    turb = np.mean(m['TURBIDITY_MAP'][1:], axis=0)
    total = carb.sum(axis=0)
    years = float(r.time[-1] - r.time[0])
    zones = [
        ('exposed photic, clear (first step)', (depth > 1.5) & (depth < 20)
         & (m['WAVE_ERG_MAP'][1] >= 10) & (m['TURBIDITY_MAP'][1] < 0.01),
         carb[0] / dt, '1 (fast)'),
        ('sheltered photic, clear (12-20 m)', (depth >= 12) & (depth <= 20)
         & (erg < 0.5) & (turb < 0.01), total / years, '0.5 (moderate)'),
        ('dim, clear (40-60 m)', (depth >= 40) & (depth <= 60) &
         (turb < 0.01), total / years, '0.2 (slow)'),
        ('muddy photic (mean clastic rate >= 0.1 m/ka)', (depth > 1) &
         (depth < 20) & (turb >= 0.1), total / years,
         '0.19 at 0.1 m/ka of mud'),
    ]
    print('  setting                                        nodes  carbonate '
          'm/ka (rule)')
    for label, mask, val, want in zones:
        v = val[mask]
        print(f'  {label:46s} {mask.sum():5d}  {v.mean() if v.size else 0:.3f}'
              f' ({want})')
    bank = (z0 > -7) & (np.arange(r.nx)[:, None] * r.cellside > 3000)
    top = r.abs_top[-1][bank]
    print(f'  bank top ({bank.sum()} nodes, 6 m deep at the start): at '
          f'{top.min():.2f} to {top.max():.2f} m at the end (sea level '
          f'{float(r.sea[-1]):g}); carbonate {total[bank].mean():.2f} m')
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
    xx = np.arange(r.nx) * r.cellside / 1000
    yy = np.arange(r.ny) * r.cellside / 1000
    for a_, f_, t_, cm in zip(
            ax, (total, np.log10(np.maximum(erg, 1e-3)), turb),
            ('carbonate (m)', 'log10 mean wave energy (W/m2)',
             'mean clastic rate (m/ka)'), ('YlGnBu', 'magma', 'copper_r')):
        im = a_.pcolormesh(xx, yy, f_.T, shading='auto', cmap=cm)
        fig.colorbar(im, ax=a_, label=t_)
        a_.contour(xx, yy, z0.T, levels=[-60, -40, -20, -6, 0], colors='k',
                   linewidths=0.4)
        a_.set_xlabel('east (km)')
        a_.set_ylabel('north (km)')
        a_.set_aspect('equal')
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def cycles_report(r, name, folder, path):
    """Exposed factory cycles (93), Model Run 2 of Burgess (2013): water
    depth at the end, stratigraphic completeness and the progradation /
    aggradation ratio counted as in the CarboCAT code (a step deposits a
    facies where it lays more than 1 mm; same facies over the last one is
    aggradation, a different one progradation), dry nodes kept dormant,
    factories within their light depth limits, and the lateral extent of
    exposure at each sea-level low; cycles.png (chronostratigraphic
    diagram at x = 25 with the sea level, end water depth)"""
    import math
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    cfg = _run_config(name)
    F = cfg.platform.factories
    ins = cfg.platform.insolation
    keys = ['CARB_OCCUPANT'] + [f'CARB_{f.name.upper()}' for f in F]
    m = _maps_of(folder, keys)
    occ = np.array(m['CARB_OCCUPANT'])          # (steps + 1, nx, ny)
    prod = np.array([m[k] for k in keys[1:]])   # (nf, steps + 1, nx, ny)
    tot = prod.sum(axis=0)[1:]
    fac = np.where(tot > 0.001, np.argmax(prod[:, 1:], axis=0) + 1, 0)
    sea = np.asarray(r.sea, np.float64)
    tops = np.array([a.astype(np.float64) for a in r.abs_top])
    wd_end = sea[-1] - tops[-1]
    print(f'  end water depth {wd_end.min():.1f} to {wd_end.max():.1f} m '
          f'(mean {wd_end.mean():.1f}); Burgess (2013): 15 to 35 m')
    # completeness as the CarboCAT code counts it: a step is depositional
    # where the node is wet and held, whatever it lays
    wet = (sea[:-1, None, None] - tops[:-1]) > 0.001
    held = (occ[1:] > 0) & wet
    c = held[:, r.nx // 2, r.ny // 2]
    print(f'  stratigraphic completeness {held.mean():.2f} over all nodes, '
          f'{c.mean():.2f} at the centre (wet and held steps; '
          f'{(fac > 0).mean():.2f} laying over 1 mm); Burgess (2013): 0.42')
    agg = prog = 0
    for ix in range(r.nx):
        for iy in range(r.ny):
            seq = fac[:, ix, iy]
            seq = seq[seq > 0]
            same = int(np.sum(seq[1:] == seq[:-1]))
            agg += same
            prog += len(seq) - 1 - same if len(seq) else 0
    print(f'  progradation / aggradation {prog / max(agg, 1):.3f} '
          f'({prog} different-facies over {agg} same-facies vertical '
          'transitions); Burgess (2013): 0.10')
    # dormancy: a node dry at the start of a step keeps its factory
    dry = (sea[:-1, None, None] - tops[:-1]) <= 0.001
    kept = (occ[1:] == occ[:-1])[dry]
    print(f'  dry nodes at the start of a step: {int(dry.sum())}; '
          f'{kept.mean() if kept.size else 1:.3f} of them keep their '
          'factory (dormant), and none grows')
    # light depth limits
    lims = []
    for i, f in enumerate(F, 1):
        lim = math.log(ins / (f.saturation * 1e-6)) / f.extinction
        wd = sea[:-1, None, None] - tops[:-1]
        bad = int(((occ[1:] == i) & (wd >= lim)).sum())
        lims.append(f'{f.name} {lim:.1f} m ({bad} held deeper)')
    print('  light depth limits: ' + ', '.join(lims))
    # exposure at each sea-level low
    lows = [k for k in range(1, len(sea) - 1)
            if sea[k] <= sea[k - 1] and sea[k] < sea[k + 1]]
    ex = [float(((sea[k] - tops[k]) <= 0.001).mean()) for k in lows]
    print('  sea-level lows (ka: dry fraction): ' + ', '.join(
        f'{float(r.time[k]):g}: {e:.2f}' for k, e in zip(lows, ex)))
    print(f'  {sum(0 < e < 1 for e in ex)} of {len(ex)} lows expose part '
          'of the platform only (discontinuous exposure surfaces)')
    shares = [(fac == i).mean() for i in range(len(F) + 1)]
    print('  steps by facies: hiatus ' + f'{shares[0]:.2f}, ' + ', '.join(
        f'{f.name} {shares[i + 1]:.2f}' for i, f in enumerate(F)))
    # figure
    from matplotlib.colors import ListedColormap
    cols = ['#d95f02', '#1b9e77', '#7570b3']
    fig, ax = plt.subplots(1, 3, figsize=(16, 5),
                           gridspec_kw={'width_ratios': [3, 1, 2]})
    ix = r.nx // 2
    yy = np.arange(r.ny) * r.cellside / 1000
    tt = np.asarray(r.time, np.float64)
    ax[0].pcolormesh(yy, tt[1:], fac[:, ix, :], shading='auto',
                     cmap=ListedColormap(['#ffffff'] + cols[:len(F)]),
                     vmin=-0.5, vmax=len(F) + 0.5)
    ax[0].set_xlabel('y (km)')
    ax[0].set_ylabel('time (ka)')
    ax[0].set_title(f'facies laid at x = {ix * r.cellside / 1000:g} km '
                    '(white: hiatus); ' + ', '.join(
                        f'{c}: {f.name}' for c, f in
                        zip(('orange', 'green', 'purple'), F)), fontsize=9)
    ax[1].plot(sea, tt, 'b')
    ax[1].set_xlabel('relative sea level (m)')
    ax[1].set_ylim(tt[0], tt[-1])
    ax[1].set_yticklabels([])
    im = ax[2].pcolormesh(np.arange(r.nx) * r.cellside / 1000, yy, wd_end.T,
                          shading='auto', cmap='Blues')
    fig.colorbar(im, ax=ax[2], label='water depth at the end (m)')
    ax[2].set_aspect('equal')
    ax[2].set_xlabel('x (km)')
    ax[2].set_ylabel('y (km)')
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def platform_report(r, name, folder, path):
    """Light-driven factory mosaic (92): the carbonate of the first step
    against the light ODE of the factory holding each node (solved apart
    by scipy), the shares of the automaton, the depth to which the ramp
    keeps up with the rise against the mean-field rate of the mosaic, and
    the facies of the deposit by depth; platform.png (deposit section,
    end occupancy, water depth)"""
    import math
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from scipy.integrate import solve_ivp
    cfg = _run_config(name)
    F = cfg.platform.factories
    ins = cfg.platform.insolation
    keys = ['CARB_OCCUPANT'] + [f'CARB_{f.name.upper()}' for f in F]
    m = _maps_of(folder, keys)
    occ = m['CARB_OCCUPANT']
    z0 = r.abs_top[0].astype(np.float64)
    s0, s1 = float(r.sea[0]), float(r.sea[1])
    dt = float(r.time[1] - r.time[0])

    def rate(f, w):
        return f.max_rate * math.tanh(ins * math.exp(-f.extinction * w) /
                                      f.saturation) if w > 0 else 0.0

    # 1. first step against the ODE, one solve per (factory, depth)
    worst, n = 0.0, 0
    for ix in range(r.nx):
        z = z0[ix, 0]
        if np.ptp(z0[ix]) > 0 or s0 - z < 0.5:
            continue
        for i, f in enumerate(F):
            sol = solve_ivp(lambda t, e: [rate(f, s0 + (s1 - s0) * t / dt -
                                               e[0])], (0, dt), [z],
                            rtol=1e-10, atol=1e-12)
            want = sol.y[0, -1] - z
            held = occ[1][ix] == i + 1
            got = m[keys[i + 1]][1][ix]
            worst = max(worst, np.abs(got[held] - want).max(initial=0),
                        np.abs(got[~held]).max(initial=0))
            n += int(held.sum())
    print(f'  first step: each factory grows the light ODE (scipy) on the '
          f'{n} under-water nodes it holds and nothing elsewhere; largest '
          f'difference {worst:.2e} m')
    # 2. the automaton
    st = np.array(occ[1:])
    share = [(st == k).mean() for k in range(len(F) + 1)]
    print('  automaton over the run: empty ' + f'{share[0]:.2f}, ' +
          ', '.join(f'{f.name} {share[i + 1]:.2f}' for i, f in
                    enumerate(F)) +
          f'; a node changes hands in {(st[1:] != st[:-1]).mean():.2f} of '
          'the moves')
    # 3. keep-up depth against the mean field
    rise = (float(r.sea[-1]) - float(r.sea[0])) / float(r.time[-1] -
                                                        r.time[0])
    mean_rate = lambda w: sum(share[i + 1] * rate(f, w)
                              for i, f in enumerate(F))
    ws = np.linspace(0.01, 60, 6000)
    rr = np.array([mean_rate(w) for w in ws])
    w_mf = ws[np.argmax(rr < rise)]
    single = []
    for f in F:
        a = rise / f.max_rate
        single.append(-math.log(math.atanh(a) * f.saturation / ins) /
                      f.extinction if a < 1 else 0.0)
    wd0 = s0 - z0.mean(axis=1)
    wd1 = float(r.sea[-1]) - r.abs_top[-1].astype(np.float64).mean(axis=1)
    sub = wd0 > 0.5
    keep = sub & (wd1 < wd0)
    edge = wd0[keep].max() if keep.any() else 0.0
    print(f'  rise {rise:g} m/ka: the ramp shoals (end water shallower than '
          f'at the start) out to {edge:.1f} m of starting water; the '
          f'mean-field rate of the mosaic equals the rise at {w_mf:.1f} m '
          '(alone each factory would keep up to ' +
          ', '.join(f'{f.name} {w:.1f} m' for f, w in zip(F, single)) + ')')
    for lo, hi in ((0.5, 5), (5, 15), (15, 25), (25, 35), (35, 47)):
        b = (wd0 >= lo) & (wd0 < hi)
        if not b.any():
            continue
        th = [np.sum(m[k][1:], axis=0)[b].mean() for k in keys[1:]]
        tot = sum(th)
        print(f'  start {lo:g}-{hi:g} m: water {wd0[b].mean():.1f} -> '
              f'{wd1[b].mean():.1f} m, carbonate {tot:.2f} m (' +
              ', '.join(f'{f.name} {t / tot if tot else 0:.2f}' for f, t in
                        zip(F, th)) + ')')
    # figure
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.4))
    xx = np.arange(r.nx) * r.cellside / 1000
    yy = np.arange(r.ny) * r.cellside / 1000
    jy = r.ny // 2
    cols = ['#d95f02', '#1b9e77', '#7570b3']
    nb = max(1, (len(r.time) - 1) // 40)  # packages of nb steps
    for k in range(0, len(r.time) - 1, nb):
        base = r.abs_top[k][:, jy].astype(np.float64)
        th = [np.sum(m[keys[i + 1]][k + 1:k + 1 + nb], axis=0)[:, jy]
              for i in range(len(F))]
        dom = np.argmax(np.array(th), axis=0)
        for i in range(len(F)):
            sel = (dom == i) & (np.sum(th, axis=0) > 0)
            ax[0].bar(xx[sel], np.sum(th, axis=0)[sel], bottom=base[sel],
                      width=r.cellside / 1000, color=cols[i % 3],
                      linewidth=0)
    ax[0].plot(xx, r.abs_top[0][:, jy], 'k', lw=0.8)
    ax[0].plot(xx, r.abs_top[-1][:, jy], 'k', lw=0.8)
    ax[0].axhline(float(r.sea[-1]), color='b', lw=0.6)
    ax[0].set_xlabel('east (km)')
    ax[0].set_ylabel('elevation (m)')
    ax[0].set_title(f'section at y = {yy[jy]:g} km (dominant factory, '
                    f'packages of {nb * dt:g} ka)')
    from matplotlib.colors import ListedColormap
    im = ax[1].pcolormesh(xx, yy, occ[-1].T, shading='auto',
                          cmap=ListedColormap(['#f0f0f0'] + cols[:len(F)]),
                          vmin=-0.5, vmax=len(F) + 0.5)
    fig.colorbar(im, ax=ax[1], ticks=range(len(F) + 1),
                 label='0 empty, ' + ', '.join(f'{i + 1} {f.name}' for i, f
                                               in enumerate(F)))
    ax[1].set_aspect('equal')
    ax[1].set_title('occupancy at the end')
    ax[2].plot(xx, wd0, 'k--', label='start')
    ax[2].plot(xx, wd1, 'k', label='end')
    ax[2].axhline(w_mf, color='r', lw=0.6, label='mean-field keep-up depth')
    ax[2].invert_yaxis()
    ax[2].set_xlabel('east (km)')
    ax[2].set_ylabel('water depth (m), mean over y')
    ax[2].legend()
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def main(argv):
    names = argv or sorted(n for n in os.listdir(HERE)
                           if n[:2].isdigit() and os.path.isdir(
                               os.path.join(HERE, n)))
    for name in names:
        ens = os.path.join(HERE, name, 'output', 'ensemble')
        if os.path.exists(os.path.join(HERE, name, 'ensemble.toml')):
            if not os.path.exists(os.path.join(ens, 'members.csv')):
                print(f'{name}: no ensemble yet')
                continue
            print(f'\n{name}')
            report = calibration_report if os.path.exists(
                os.path.join(ens, 'best.csv')) else ensemble_report
            report(name, ens, os.path.join(HERE, name, 'output',
                                           'summary.png'))
            continue
        res = os.path.join(HERE, name, 'output', 'result.gridb')
        if not os.path.exists(res):
            print(f'{name}: no result yet')
            continue
        r = Result(res)
        with open(os.path.join(HERE, name, 'run.toml'), encoding='utf-8') as f:
            tables = f.read()
        if not any(t in tables for t in ('[growth', '[pelagic',
                                         '[carbonatePlatform',
                                         '[paleoEnvironment')):
            # Result names 1 mm carbonate; without these it is sand
            r.names = [f'{d:g} mm' if n == 'carbonate' else n
                       for n, d in zip(r.names, r.diam)]
        r.names = NAMES.get(name, r.names)
        print(f'\n{name}')
        for k, v in measures(r).items():
            print(f'  {k:34s} {v}')
        title = open(os.path.join(HERE, name, 'run.toml')).readline()
        ysec, xsec = SECTIONS.get(name, (5.0, 8.0))
        figure(r, os.path.join(HERE, name, 'output', 'summary.png'),
               f'{name}: {title[2:].strip()}', ysec, xsec)
        out = os.path.join(HERE, name, 'output')
        if any(f.endswith('.sgy') and not f.startswith('carbonate_')
               for f in os.listdir(out)):
            seismic_report(r, name, out, os.path.join(out, 'seismic.png'))
        if r.prov is not None:
            provenance_report(r, name, out,
                              os.path.join(out, 'provenance.png'))
        if r.facies is not None:
            facies_report(r, name, out, os.path.join(out, 'facies.png'))
        if any(f.endswith('.ckpt') for f in os.listdir(out)):
            checkpoint_report(name, out)
        if os.path.exists(os.path.join(out, 'model.grdecl')):
            export_report(r, name, out, os.path.join(out, 'reservoir.png'))
        if any(k == 'LD_RAIN' for k, _ in read_gridb(res)):
            rain_report(r, name, out, os.path.join(out, 'rain.png'))
        if '_law_' in name:
            law_report(r, name, out, os.path.join(out, 'law.png'))
        if slope_run(name):
            slope_report(r, name, out, os.path.join(out, 'slope.png'))
        if os.path.exists(os.path.join(out, 'budget.csv')):
            budget_report(r, name, out, os.path.join(out, 'budget.png'))
        if os.path.isdir(os.path.join(HERE, name, 'interpretation')):
            import_report(r, name, out, os.path.join(out, 'imported.png'))
        keys = {k for k, _ in read_gridb(res)}
        if 'AEOLIAN_FLUX' in keys and name.endswith('deflation_plain_lake'):
            aeolian_report(r, name, out, os.path.join(out, 'aeolian.png'))
        if 'ENV_FLOW_SPEED' in keys:
            fields_report(r, name, out, os.path.join(out, 'fields.png'))
        elif any(k.startswith('PRODUCER_') for k in keys) and \
                'classed' not in name:
            environment_report(r, name, out,
                               os.path.join(out, 'environment.png'))
        if 'ENV_CLASS' in keys:
            class_report(r, name, out, os.path.join(out, 'classes.png'))
        if os.path.exists(os.path.join(out, 'sequence.csv')):
            sequence_report(r, name, out, os.path.join(out, 'sequence.png'))
        if name.endswith('strike_slip_offset_drainage'):
            offset_report(r, name, out, os.path.join(out, 'offset.png'))
        if name.endswith('migrating_flexural_foredeep'):
            foredeep_report(r, name, out, os.path.join(out, 'foredeep.png'))
        if name.endswith('margin_trajectories_wheeler'):
            trajectory_report(r, name, out, os.path.join(out, 'wheeler.png'))
        if name.endswith('fan_delta_collapse'):
            fan_delta_report(r, name, out, os.path.join(out, 'fandelta.png'))
        if name.endswith('wave_fronts_shoal_breakwater'):
            wave_front_report(r, name, out,
                              os.path.join(out, 'wavefronts.png'))
        if name.endswith('fuzzy_carbonate_platform'):
            fuzzy_report(r, name, out, os.path.join(out, 'fuzzy.png'))
        if name.endswith('light_factory_mosaic'):
            platform_report(r, name, out, os.path.join(out, 'platform.png'))
        if name.endswith('exposed_factory_cycles'):
            cycles_report(r, name, out, os.path.join(out, 'cycles.png'))
        if name.endswith('active_layer_ramp') or \
                name.endswith('reef_rubble_ramp') or \
                name.endswith('solver_wave_ramp'):
            ramp_report(r, name, out, os.path.join(out, 'ramp.png'))
        if name.endswith('trade_wind_atoll'):
            atoll_report(r, name, out, os.path.join(out, 'atoll.png'))
        if name.endswith('keep_up_factory_statistics') or \
                name.endswith('downslope_carried_facies'):
            statistics_report(r, name, out, os.path.join(out, 'stats.png'))
        if name.endswith('luconia_measured_inputs'):
            luconia_measured_report(r, name, out, os.path.join(
                out, 'luconia_measured.png'))
        if name.endswith('luconia_fitted_drowning'):
            luconia_fitted_report(r, name, out, os.path.join(
                out, 'luconia_fitted.png'))
        if name.endswith('central_luconia_platform'):
            luconia_report(r, name, out, os.path.join(out, 'luconia.png'))
        if name.endswith('onshore_island_progradation'):
            islands_report(r, name, out, os.path.join(out, 'islands.png'))
        if name.endswith('luconia_platform_seismic'):
            platform_seismic_report(r, name, out,
                                    os.path.join(out, 'seismic.png'))
        if name.endswith('current_swept_horst'):
            horst_report(r, name, out, os.path.join(out, 'horst.png'))
        if name.endswith('backstepping_isolated_platform'):
            backstep_report(r, name, out, os.path.join(out, 'backstep.png'))
        if name.endswith('bahama_bank_supply'):
            bahama_report(r, name, out, os.path.join(out, 'bahama.png'))
        if name.endswith('ooid_ramp'):
            ooid_ramp_report(r, name, out, os.path.join(out, 'ramp.png'))
        if name.endswith('windward_rim'):
            barrier_reef_report(r, name, out, os.path.join(out, 'reef.png'))
        if name.endswith('tidal_funnel'):
            tidal_delta_report(r, name, out, os.path.join(out, 'delta.png'))
        if name.endswith('basin_floor_lobes'):
            navy_report(r, name, out, os.path.join(out, 'navy_fan.png'))
        if name.endswith('gullied_slope'):
            gully_report(r, name, out, os.path.join(out, 'gullies.png'))
        if name.endswith('sinuous_floodbelt'):
            floodbelt_report(r, name, out, os.path.join(out, 'belts.png'))
        if name.endswith('incised_valley_fill'):
            valley_report(r, name, out, os.path.join(out, 'valley.png'))
        if name.endswith('fault_block_couplings'):
            coupling_report(r, name, out, os.path.join(out, 'coupling.png'))
        if name.endswith('mixed_shelf_lagoon'):
            shelf_report(r, name, out, os.path.join(out, 'shelf.png'))
        if name.endswith('seaway_current_platform'):
            seaway_report(r, name, out, os.path.join(out, 'seaway.png'))
        if name.endswith('turbid_bay_coral_limit'):
            turbid_report(r, name, out, os.path.join(out, 'turbid.png'))


def turbid_report(r, name, folder, path):
    """Turbid bay (111) and its variant without the water-quality table
    (no_water_quality): coral and ramp made, by the suspended load of the
    water (mean over the run, mg/L), and turbid.png (suspended load, coral
    thickness of both runs)"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    keys = ['ENV_SUSPENDED', 'CARB_CORAL', 'CARB_RAMP']
    runs = [('with table', _maps_of(folder, keys))]
    v = os.path.join(folder, 'no_water_quality')
    if os.path.exists(os.path.join(v, 'result.gridb')):
        runs.append(('no table', _maps_of(v, keys)))
    a2 = r.cellside ** 2
    sus = np.mean(runs[0][1]['ENV_SUSPENDED'][1:], axis=0) * 1000.0
    print(f'  suspended load (mean over the run): median {np.median(sus):.1f}'
          f' mg/L, {100 * np.mean(sus < 10):.0f} % of the bay under 10 mg/L')
    bins = ((0, 10), (10, 30), (30, 100), (100, np.inf))
    coral = {}
    for lab, m in runs:
        c = np.sum(m['CARB_CORAL'][1:], axis=0)
        p = np.sum(m['CARB_RAMP'][1:], axis=0)
        coral[lab] = c
        print(f'  {lab}: coral {c.sum() * a2 / 1e9:.2f} km3, ramp '
              f'{p.sum() * a2 / 1e9:.2f} km3')
        for lo, hi in bins:
            k = (sus >= lo) & (sus < hi)
            print(f'    {lo:g}-{hi:g} mg/L ({100 * k.mean():.0f} % of the '
                  f'bay): coral {c[k].mean():.2f} m, ramp {p[k].mean():.2f} '
                  f'm')
    fig, ax = plt.subplots(1, len(runs) + 1, figsize=(5 * (len(runs) + 1),
                                                       4))
    km = r.cellside / 1000
    ext = [0, r.nx * km, 0, r.ny * km]
    im = ax[0].imshow(np.log10(np.maximum(sus, 0.1)).T, origin='lower',
                      extent=ext, cmap='copper_r')
    fig.colorbar(im, ax=ax[0], label='log10 mg/L')
    ax[0].set_title('suspended load, mean over the run')
    vmax = max(np.percentile(c, 99) for c in coral.values())
    for a_, lab in zip(ax[1:], coral):
        im = a_.imshow(coral[lab].T, origin='lower', extent=ext,
                       cmap='viridis', vmin=0, vmax=vmax)
        fig.colorbar(im, ax=a_, label='m')
        a_.contour((np.arange(r.nx) + 0.5) * km, (np.arange(r.ny) + 0.5) *
                   km, sus.T, [10, 100], colors='w', linewidths=0.8)
        a_.set_title(f'coral made ({lab}); 10 and 100 mg/L')
    for a_ in ax:
        a_.set_xlabel('x (km)')
        a_.set_ylabel('y (km)')
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def bahama_report(r, name, folder, path):
    """Great Bahama Bank mud limited by the supply (107) and its variants
    (mixing_low, mixing_high, yield_low): the mud laid and the supply share
    across the bank against Broecker and Takahashi (1966: precipitation 50
    mg cm-2 yr-1 on average, soft mud 1.5 m in 5000 years, most of the
    excess carbonate gone by the lee of Andros), and bahama.png"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    runs = [('base', r, folder)]
    for v in ('mixing_low', 'mixing_high', 'yield_low'):
        res = os.path.join(folder, v, 'result.gridb')
        if os.path.exists(res):
            runs.append((v, Result(res), os.path.join(folder, v)))
    x = (np.arange(r.nx) + 0.5) * r.cellside / 1000.0 - 2.0  # km from edge
    bank = (x > 0) & (x < 87)
    dur = float(r.time[-1] - r.time[0])
    print('  run           mud on the bank: mean m (mg cm-2 yr-1 at 1 g/cm3) '
          '| m at 10/25/50/67/85 km | supply share at 10/25/50/67/85 km')
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.2))
    for label, rr, fo in runs:
        th = (rr.surf[-1] - rr.surf[0]).mean(axis=1)
        sup = _maps_of(fo, ['CARB_SUPPLY'])['CARB_SUPPLY']
        c = np.asarray(sup[-1]).mean(axis=1) if sup else np.full(r.nx, np.nan)
        at = [int(np.argmin(abs(x - d))) for d in (10, 25, 50, 67, 85)]
        mean = float(th[bank].mean())
        print(f'  {label:12s}  {mean:.2f} ({mean / dur * 100:.0f}) | ' +
              ' '.join(f'{th[i]:.2f}' for i in at) + ' | ' +
              ' '.join(f'{c[i]:.2f}' for i in at))
        ax[0].plot(x[bank], th[bank], label=label)
        ax[1].plot(x[bank], c[bank], label=label)
    ax[0].axhline(1.5, color='k', ls=':', lw=0.8)
    ax[0].set_title('mud laid in 5 ka (dotted: mean soft mud, Broecker and '
                    'Takahashi 1966)', fontsize=9)
    ax[0].set_xlabel('km from the western bank edge')
    ax[0].set_ylabel('m')
    ax[1].set_title('share of the open-sea carbonate left in the water',
                    fontsize=9)
    ax[1].set_xlabel('km from the western bank edge')
    for a in ax:
        a.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def ooid_ramp_report(r, name, folder, path):
    """The ooid ramp (08) against nature: the shore, the distances of the
    2, 5 and 10 m contours from it, the share of ooids in the top 10 cm by
    depth, the thickness and the steepest slope, and ramp.png"""
    x = np.arange(r.nx) * r.cellside / 1000
    z = [a.astype(np.float64) - s for a, s in zip(r.abs_top, r.sea)]

    def contour(bed, depth):      # km from the west, median of the rows
        out = []
        for row in bed.T:
            k = np.where(row > -depth)[0]
            if len(k) and k[-1] + 1 < r.nx:
                k = k[-1]
                out.append(x[k] + (row[k] + depth) / (row[k] - row[k + 1]) *
                           (x[1] - x[0]))
        return float(np.median(out)) if out else math.nan

    # today's sea level for the start too, as on the map
    beds = (('start', r.abs_top[0].astype(np.float64) - r.sea[-1]),
            ('end', z[-1]))
    for label, bed in beds:
        shore = contour(bed, 0)
        print(f'  {label}: shore at {shore:.2f} km; water 2, 5 and 10 m deep '
              + ', '.join(f'{contour(bed, d) - shore:.2f}'
                          for d in (2, 5, 10)) +
              ' km from it (map 0.7, 1.25, 2.9)')
    print('  shore (km) at the sea level of the time: ' + ', '.join(
        f'{float(r.time[k]):.1f} ka {contour(z[k], 0):.2f}'
        for k in np.linspace(0, len(z) - 1, 8).round().astype(int)))
    th = np.clip(r.thickness(), 0, None).astype(np.float64)
    left = np.full(z[0].shape, 0.1)
    ooid = np.zeros_like(left)    # m of ooids in the top 0.1 m
    for t, f in zip(th[::-1], r.frac[:0:-1, 0]):
        take = np.minimum(t, left)
        ooid += take * f
        left -= take
    share = 100 * ooid / 0.1
    bins = ((0, 1), (1, 2), (2, 5), (5, 10), (10, 15))
    print('  ooids in the top 10 cm, by depth: ' + ', '.join(
        f'{a}-{b} m {share[m].mean():.0f} %' for a, b in bins
        for m in [(-z[-1] >= a) & (-z[-1] < b)] if m.any()) +
        ' (nature: nearly pure to about 2 m, then skeletal sand)')
    dz = (r.abs_top[-1] - r.abs_top[0]).astype(np.float64)
    mean, sea = dz.mean(axis=1), z[-1] < 0
    print(f'  thickest {mean.max():.1f} m at {x[mean.argmax()]:.1f} km (mean '
          f'along the coast), {dz.max():.1f} m in one cell; less than 2 m in '
          f'{100 * (dz[sea] < 2).mean():.0f} % of the sea (nature: up to '
          'about 10 m, large areas less than 2 m)')
    steep = [np.degrees(np.arctan(np.abs(np.diff(a, axis=0)) /
                                  r.cellside)).max()
             for a in (z[0].mean(axis=1)[:, None],
                       z[-1].mean(axis=1)[:, None], z[-1])]
    print(f'  steepest slope {steep[1]:.2f} degrees (mean along the coast; '
          f'start {steep[0]:.2f}), {steep[2]:.2f} between two cells')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.4))
    ax[0].plot(x, beds[0][1].mean(axis=1), 'k--', lw=1, label='start')
    ax[0].plot(x, z[-1].mean(axis=1), 'k', lw=1.5, label='end')
    shore = contour(z[-1], 0)
    ax[0].plot([shore + d for d in (0, 0.7, 1.25, 2.9)], [0, -2, -5, -10],
               'o', color='#d95f02', label='map (Loreau and Purser 1973)')
    ax[0].axhline(0, color='#1f78b4', lw=0.8)
    ax[0].set_xlim(0, 10)
    ax[0].set_ylim(-13, 2)
    ax[0].set_xlabel('km from the west')
    ax[0].set_ylabel('m from the sea level at the end')
    ax[0].set_title('bed, mean along the coast')
    ax[0].legend(fontsize=8)
    im = ax[1].pcolormesh(x, np.arange(r.ny) * r.cellside / 1000, share.T,
                          shading='auto', cmap='YlOrBr', vmin=0, vmax=100)
    lines = ax[1].contour(x, np.arange(r.ny) * r.cellside / 1000, z[-1].T,
                          levels=[-10, -5, -2, 0], colors='k',
                          linewidths=0.8, linestyles='solid')
    ax[1].clabel(lines, fmt=lambda v: f'{abs(v):g} m', fontsize=8)
    ax[1].set_xlim(0, 10)
    ax[1].set_xlabel('km from the west')
    ax[1].set_ylabel('km from the south')
    ax[1].set_title('ooids in the top 10 cm; depth of the water')
    fig.colorbar(im, ax=ax[1], label='%')
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


# Reef at Carrie Bow Cay: metres along the study transect and depth (m), from
# the text and table 1 of Ruetzler and Macintyre (1982)
CARRIE_BOW = [(10, 1.8), (50, 1.4), (100, 1.0), (197, 0.6), (255, 0.2),
              (270, 0.1), (302, 1.8), (370, 5), (480, 10), (550, 15),
              (575, 22), (595, 23), (615, 22), (625, 13), (645, 14),
              (655, 30)]
# Water depth at the cores (Shinn et al. 1982, table 5): RC1, 60 m seaward of
# the crest; CB1, 150 m west of the cay; CB2 lies 150 m outside the grid
CARRIE_BOW_CORES = [('RC1', 335, 6.7), ('CB1', -80, 2.5), ('CB2', -2740, 7.3)]
# Depth (m below today's sea) and age (ka, middle of the calibrated range) of
# the 36 corals along the barrier reef (Gischler and Hudson 2004, tables 1, 2)
BELIZE_CORALS = [
    (3.1, 4.875), (8.4, 6.445), (14.2, 7.325), (2.3, 5.055), (4.7, 6.675),
    (4.4, 6.65), (9.3, 7.705), (20.9, 7.755), (2.3, 3.235), (6.6, 6.61),
    (9.9, 7.685), (3.7, 0.99), (8.2, 6.135), (14.9, 7.66), (3.8, 4.435),
    (8.2, 5.81), (3.6, 4.695), (7.0, 5.85), (3.2, 2.975), (8.6, 6.0),
    (14.8, 6.99), (20.3, 8.26), (4.1, 0.66), (11.9, 5.34), (16.7, 7.07),
    (21.0, 8.04), (2.5, 5.39), (4.5, 6.22), (7.3, 7.46), (2.3, 5.34),
    (4.7, 6.525), (7.1, 6.995), (11.4, 8.148), (12.8, 6.963), (8.6, 6.259),
    (9.5, 6.705)]


def barrier_reef_report(r, name, folder, path):
    """The barrier reef (09) against Carrie Bow Cay: the crest, the flat and
    the lagoon behind it, the fore reef, the thickness, the bound and loose
    parts, the waves behind the crest and the reef top through time, and
    reef.png, with the variant without a speed curve where it was run"""
    def bed(q):                          # transect (m), depth (m) of the end
        return (np.arange(q.nx) * q.cellside - 2740.0,
                q.sea[-1] - q.abs_top[-1].astype(np.float64))

    def seaward(depth, limit):  # seaward end of the bed shallower than limit
        out = []
        for row in depth.T:
            k = np.where(row < limit)[0]
            if len(k) and k[-1] + 1 < r.nx:
                k = k[-1]
                out.append(x[k] + (limit - row[k]) / (row[k + 1] - row[k]) *
                           r.cellside)
        return np.array(out)

    x, d = bed(r)
    mean = np.median(d, axis=1)
    at = lambda place: float(np.interp(place, x, mean))
    front = seaward(d, 0.5)
    if not len(front):
        print(f'  no crest within 0.5 m of the sea; shallowest {d.min():.1f} '
              'm')
    else:
        crest = float(np.median(front))
        flat = {}
        for limit in (0.1, 1, 2):        # landward end of the reef flat
            deep = np.where((mean > limit) & (x < crest - r.cellside))[0]
            flat[limit] = crest - x[deep[-1]] if len(deep) else math.inf
        print(f'  crest: 0.5 m of water at {crest:.0f} m on the transect '
              f'({front.min():.0f}-{front.max():.0f} along the reef; nature '
              '275), ' + ', '.join(
                  f'shallower than {k:g} m for ' + (
                      f'{v:.0f} m' if v < math.inf else
                      'the whole way to the west edge')
                  for k, v in flat.items()) +
              ' behind it (nature: crest 20-35 m wide, then 0.1-1 m deep for '
              '195 m)')
        print(f'  lagoon: {at(crest - 1000):.1f} m deep 1 km and '
              f'{at(crest - 2000):.1f} m 2 km behind the crest, '
              f'{d[0].mean():.1f} m at the west edge')
        th = np.clip(r.thickness(), 0, None).astype(np.float64)
        col = (x >= crest - 100) & (x <= crest)
        total = th.sum(axis=0)
        parts = (th[:, None] * r.frac[1:]).sum(axis=0)   # sediment, x, y
        print(f'  thickness: {total[col].mean():.1f} m in the last 100 m '
              f'behind the edge of the crest, '
              f'{np.interp(335, x, total.mean(axis=1)):.1f} m at core RC1 '
              '(nature over 18), '
              f'{np.interp(90, x, total.mean(axis=1)):.1f} m under the cay '
              '(nature 16)')
        loose = 100 * (1 - parts[0][col].sum() / total[col].sum())
        back = (x >= crest - 220) & (x <= crest - 30)
        left = np.full(total.shape, 1.0)
        bound = np.zeros_like(left)      # m of bound reef in the top 1 m
        for t, f in zip(th[::-1], r.frac[:0:-1, 0]):
            take = np.minimum(t, left)
            bound += take * f
            left -= take
        print(f'  loose part: {loose:.0f} % at the crest (nature 31 % of the '
              f'cores), {100 * (1 - bound[back].mean()):.0f} % of the top 1 m '
              'of the flat behind it (nature: sand and rubble)')
        waves = [v for k, v in read_gridb(r.path) if k == 'WAVE_HEIGHT']
        if waves:
            h = waves[-1].astype(np.float64).mean(axis=1)
            print(f'  waves: {100 * np.interp(crest - 50, x, h) / h[-1]:.0f}, '
                  f'{100 * np.interp(crest - 100, x, h) / h[-1]:.0f} and '
                  f'{100 * np.interp(crest - 300, x, h) / h[-1]:.0f} % of '
                  'their height 50, 100 and 300 m behind the edge of the '
                  'crest (another model for this reef: 12-21 %)')
    speed = [v for k, v in read_gridb(r.path) if k == 'WAVE_BED_SPEED']
    if speed:
        u = np.median(speed[-1].astype(np.float64), axis=1)
        print('  fastest waves at the bed (m/s) at ' + ', '.join(
            f'{p} m {np.interp(p, x, u):.2f}'
            for p in (-2000, -500, 100, 335, 370, 480, 595, 635)) +
            f'; the largest of any cell and step '
            f'{max(float(v.max()) for v in speed):.2f}')
    ridge = (x >= 600) & (x <= 700)
    print(f'  outer ridge: least depth between 600 and 700 m '
          f'{mean[ridge].min():.1f} m (nature 12-14), sand trough before it '
          f'{mean[(x >= 550) & (x <= 620)].max():.1f} m (nature 23)')
    print('  water depth on the transect, model (nature): ' + ', '.join(
        f'{p} m {at(p):.1f} ({v:g})' for p, v in CARRIE_BOW if p > 270))
    print('  water depth at the cores, model (nature): ' + ', '.join(
        f'{n} {at(p):.1f} ({v:g})' for n, p, v in CARRIE_BOW_CORES))
    # the reef top through time, at the crest and where the limestone is highest
    top = np.array([np.median(a.astype(np.float64), axis=1)
                    for a in r.abs_top]) - float(r.sea[-1])
    place = crest - 25 if len(front) else 250.0
    ago = float(r.time[-1]) - r.time.astype(np.float64)
    line, cay = (np.array([np.interp(p, x, t) for t in top])
                 for p in (place, 90))
    corals = np.array(BELIZE_CORALS)
    for label, way in (('at the crest', line), ('under the cay', cay)):
        gap = corals[:, 0] + np.interp(corals[:, 1], ago[::-1], way[::-1])
        print(f'  reef top {label} against the 36 dated corals along the '
              f'barrier: {(gap >= 0).sum()} lie below it, as a coral must; '
              f'{(gap < 0).sum()} above it, at most {max(-gap.min(), 0):.1f} '
              f'm; the top is on the mean {abs(gap.mean()):.1f} m '
              + ('above' if gap.mean() > 0 else 'below') + ' the corals; '
              f'it comes within 0.5 m of the sea '
              + (f'{ago[k[0]]:.1f} ka ago' if len(
                  k := np.where(r.sea - r.sea[-1] - way < 0.5)[0])
                 else 'never'))
    rate = np.diff(line) / np.diff(r.time.astype(np.float64))
    print(f'  growth at the crest {rate.min():.2f}-{rate.max():.2f} m/ka, '
          f'{(line[-1] - line[0]) / (ago[0] - ago[-1]):.2f} on the mean '
          '(nature, between dates: 0.87-6.59, mean 3.25)')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.6),
                           gridspec_kw={'width_ratios': [1.2, 1.2, 1]})
    other = os.path.join(folder, 'no_speed_curve', 'result.gridb')
    runs = [(r, 'k', 'model')]
    if os.path.exists(other):
        runs.append((Result(other), '#7570b3', 'model without a speed '
                     'curve'))
    for a in ax[:2]:
        a.plot(x, np.median(r.abs_top[0], axis=1), color='0.6', lw=1.2,
               label='older limestone (put in)')
        for q, colour, label in runs:
            xq, dq = bed(q)
            a.plot(xq, -np.median(dq, axis=1), color=colour, lw=1.5,
                   label=label)
        a.plot(*np.array([(p, -v) for p, v in CARRIE_BOW]).T, 'o-', ms=4,
               lw=0.8, color='#d95f02', label='measured transect')
        a.plot(*np.array([(p, -v) for _, p, v in CARRIE_BOW_CORES]).T, 's',
               color='#1b9e77', label='water depth at cores')
        a.axhline(0, color='#1f78b4', lw=0.8)
        a.set_xlabel('m along the transect (west to east)')
        a.set_ylabel('m from the sea of today')
    ax[0].set_xlim(x[0], 800)
    ax[0].set_ylim(-45, 2)
    ax[0].set_title('median along the reef')
    ax[1].set_xlim(-200, 700)
    ax[1].set_ylim(-45, 2)
    ax[1].set_title('the reef front')
    ax[1].legend(fontsize=7, loc='lower left')
    ax[2].plot(ago, r.sea - r.sea[-1], color='#1f78b4', label='sea level')
    ax[2].plot(ago, line, 'k', label='reef top at the crest')
    ax[2].plot(ago, cay, 'k--', lw=1, label='reef top under the cay')
    ax[2].plot(corals[:, 1], -corals[:, 0], '+', color='#d95f02',
               label='36 dated corals')
    ax[2].invert_xaxis()
    ax[2].set_xlabel('thousand years ago')
    ax[2].set_ylabel('m from the sea of today')
    ax[2].set_title('reef top through time')
    ax[2].legend(fontsize=7, loc='lower right')
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def tidal_delta_report(r, name, folder, path):
    """The Fly River delta (06) against nature: where the river's sediment
    went, by the depth at the start, the accumulation rates, the channels of
    the estuary, the advance of the prodelta slope and the peak currents.
    path: None or the PNG of the change of the bed and the currents"""
    x = np.arange(r.nx)[:, None] * r.cellside / 1000 * np.ones((1, r.ny))
    z0, z1 = r.abs_top[0] - r.sea[0], r.abs_top[-1] - r.sea[-1]
    dz, cell = z1 - z0, (r.cellside / 1000) ** 2          # m, km2
    years = float(r.time[-1] - r.time[0]) * 1000
    import tomllib
    with open(os.path.join(HERE, name, 'run.toml'), 'rb') as f:
        src = tomllib.load(f)['channel'][0]['sources'][0][3:]
    supply = sum(src) * 365.25 * 86400 * years / 1e6      # Mm3 = m x km2
    coast = 120.0
    sea = (x >= coast) & (z0 < 0)
    zones = (('estuary', (x < coast) & (z0 < 0), ''),
             ('delta front, under 17 m', sea & (z0 > -17), '28 %, 1.7 cm/a'),
             ('prodelta, 17-45 m', sea & (z0 <= -17) & (z0 > -45),
              '26 %, 4.0 cm/a'),
             ('distal, over 45 m', sea & (z0 <= -45), '1 %, 0.39 cm/a'),
             ('islands and land', z0 >= 0, ''))
    print(f'  river: {supply / 1000:.2f} km3 with pores in {years:g} years; '
          'nature: Harris et al. (1993)')
    left = kept = 100.0
    th = r.thickness().clip(0)
    own = None if r.prov is None or 'river' not in r.sources else \
        (th * r.prov[1:, r.sources.index('river')]).sum(axis=0)
    print('  net change of the ground (laid less eroded), and the river\'s '
          'own sediment left there, in % of what the river brought:')
    for label, m, nature in zones:
        share = 100 * dz[m].sum() * cell / supply
        left -= share
        laid = th[:, m].sum()
        mud = (th * r.frac[1:, -1])[:, m].sum() / laid if laid else 0
        mine = '' if own is None else \
            f', own {100 * own[m].sum() * cell / supply:5.1f} %'
        if own is not None:
            kept -= 100 * own[m].sum() * cell / supply
        print(f'  {label:24s} net {share:6.1f} %{mine}, '
              f'{dz[m].mean() / years * 100:6.2f} cm/a over '
              f'{m.sum() * cell:.0f} km2, {mud * 100:.0f} % mud in what '
              'was laid' + (f' (nature {nature})' if nature else ''))
    print(f'  {"off the grid":24s} net {left:6.1f} %' +
          ('' if own is None else f', own {kept:5.1f} %') +
          ' (nature 45 %, with what stays in the estuary)')
    fifth = max((len(r.time) - 1) // 5, 1)
    print('  the same, one fifth of the run after the other: net % of what '
          'the river brought in it (cm/a)')
    for label, m, _ in zones[:4]:
        print(f'  {label:24s} ' + ', '.join(
            f'{100 * d * m.sum() * cell / supply * years / dt:.0f} '
            f'({d / dt * 100:.2f})'
            for k in range(0, 5 * fifth, fifth)
            for d, dt in [((r.abs_top[k + fifth] - r.abs_top[k])[m].mean(),
                           float(r.time[k + fifth] - r.time[k]) * 1000)]))
    est = (x < coast) & (z0 < 0)
    for label, m in (('estuary', est), ('head, x < 60 km', est & (x < 60)),
                     ('outer part', est & (x >= 60))):
        wet0, wet1 = m, (x < coast) & (z1 < 0) & \
            ((x < 60) if 'head' in label else
             (x >= 60) if 'outer' in label else True)
        text = [f'{w.sum() * cell:.0f} km2' + (
            f', mean depth {-z[w].mean():.1f} m, deepest '
            f'{-z[w].min():.1f} m' if w.any() else '')
            for w, z in ((wet0, z0), (wet1, z1))]
        print(f'  open water, {label}: {text[0]}; at the end {text[1]}')

    def advance(depths):                   # km, mean along the coast
        return np.mean([((z1 > -d) & (x >= coast)).sum() -
                        ((z0 > -d) & (x >= coast)).sum()
                        for d in depths]) / r.ny * r.cellside / 1000
    print(f'  advance of the slope: 20-40 m contours '
          f'{advance(range(20, 41, 2)) * 1000 / years:.1f} m/a (nature about '
          f'6), 10 m contour {advance([10]) * 1000 / years:.1f} m/a')
    tide = _maps_of(folder, ['TIDE_VELOCITY_MAP'])
    tide = tide.get('TIDE_VELOCITY_MAP') if tide else None
    if tide is not None and len(tide):
        for label, u, z in (('first step', tide[0], z0),
                            ('last step', tide[-1], z1)):
            u = np.asarray(u)
            ch, fr = (x < coast) & (z < -2), (x >= coast) & (z > -17) & \
                (z < -2)
            print(f'  peak tidal current, {label}: channels median '
                  f'{np.median(u[ch]):.2f}, highest tenth over '
                  f'{np.percentile(u[ch], 90):.2f} m/s; front median '
                  f'{np.median(u[fr]):.2f}, 15 km off the coast '
                  f'{np.median(u[int(coast) + 15]):.2f} m/s')
    if path:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        ext = (0, r.nx * r.cellside / 1000, 0, r.ny * r.cellside / 1000)
        fig, ax = plt.subplots(2, 2, figsize=(14, 9))
        for a, v, title, kw in (
                (ax[0, 0], z0, 'surface at the start (m)',
                 dict(cmap='terrain', vmin=-50, vmax=30)),
                (ax[0, 1], z1, f'surface after {years:g} years (m)',
                 dict(cmap='terrain', vmin=-50, vmax=30)),
                (ax[1, 0], dz, 'change of the surface (m)',
                 dict(cmap='RdBu', vmin=-12, vmax=12)),
                (ax[1, 1], np.zeros_like(z0) if tide is None or
                 not len(tide) else np.asarray(tide[-1]),
                 'peak tidal current, last step (m/s)',
                 dict(cmap='viridis', vmin=0, vmax=1.2))):
            im = a.imshow(v.T, origin='lower', extent=ext, **kw)
            a.contour(np.linspace(0, ext[1], r.nx), np.linspace(
                0, ext[3], r.ny), z1.T, levels=[-45, -17, 0], colors='k',
                linewidths=0.6, linestyles='solid')
            a.set_title(title + '; lines: 0, 17 and 45 m deep at the end',
                        fontsize=9)
            a.set_xlabel('km')
            fig.colorbar(im, ax=a, shrink=0.8)
        fig.tight_layout()
        fig.savefig(path, dpi=100)
        plt.close(fig)


def navy_report(r, name, folder, path):
    """Navy Fan (13): what each flow of the history laid in the areas of the
    fan, and the two measured beds alone (variants, where they have been run)
    against nature. path: None or a PNG"""
    from make_examples import NAVY_AREAS, NAVY_BEDS, navy_areas, navy_floor
    cs = r.cellside / 1000
    areas = navy_areas(navy_floor(r.cellside)[1], r.cellside)

    def row(label, d):
        v = [d[areas == k].sum() * cs * cs for k in (1, 2, 3, 4, 5, 0)]
        print(f'  {label:28s}' + ''.join(f'{x:8.1f}' for x in v) +
              f'   {d.min():6.2f} to {d.max():.2f} m')

    print('  net volume, 1e6 m3 with pores: ' + ', '.join(NAVY_AREAS) +
          ', beside the fan; change of the bed')
    tops = np.asarray(r.abs_top, float)
    steps = [k for k in range(1, len(tops))
             if np.abs(tops[k] - tops[k - 1]).max() > 0]
    for k in steps:
        row(f'flow in the step to {float(r.time[k]) + 0.0:g} ka',
            tops[k] - tops[k - 1])
    row('all of them', tops[-1] - tops[0])
    alone = {}
    for bed, (sand, mud) in NAVY_BEDS.items():
        res = os.path.join(folder, f'turbidite_{bed}', 'result.gridb')
        if not os.path.exists(res):
            continue
        v = Result(res)
        alone[bed] = np.asarray(v.abs_top[-1] - v.abs_top[0], float)
        row(f'Turbidite {bed} alone', alone[bed])
        print(f'  {"  nature (Bowen et al.)":28s}' + ''.join(
            f'{a + b:8.1f}' for a, b in zip(sand, mud)))
    if path is None:
        return
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    ext = (0, r.nx * cs, 0, r.ny * cs)
    x, y = (np.arange(r.nx) + 0.5) * cs, (np.arange(r.ny) + 0.5) * cs
    show = [('six sandy flows, 10 to 7 ka ago (m)',
             tops[steps[-2]] - tops[0], 3),
            ('the muddy flow at the end (m)', tops[-1] - tops[steps[-2]],
             0.5)] + [(f'Turbidite {b} alone (m)', d, 0.5)
                      for b, d in alone.items()]
    fig, ax = plt.subplots(1, 1 + len(show), figsize=(5.2 * (1 + len(show)),
                                                      6.2))
    for a, (label, d, most) in zip(ax, [('sea floor (m)', tops[0], 0)] +
                                   show):
        kw = dict(cmap='RdBu', vmin=-most, vmax=most) if most else \
            dict(cmap='viridis', vmin=-1925, vmax=-1700)
        im = a.imshow(d.T, origin='lower', extent=ext, **kw)
        a.contour(x, y, tops[0].T, levels=np.arange(-1920, -1690, 20),
                  colors='k', linewidths=0.3)
        for k in range(1, 6):
            a.contour(x, y, (areas == k).T.astype(float), levels=[0.5],
                      colors='tab:orange', linewidths=0.7)
        a.set_xlim(8, 47)
        a.set_ylim(4, 55)
        a.set_title(label, fontsize=10)
        a.set_xlabel('km')
        fig.colorbar(im, ax=a, shrink=0.8)
    fig.tight_layout()
    fig.savefig(path, dpi=90)
    plt.close(fig)


GULLY_TIMES = ((-40, 'LGS', 1.5), (-25, 'MGS', 2.1), (-18, 'lowstand', 1.8),
               (0, 'sea floor', 1.4))  # ka, name, mean relief in nature (m)


def gully_relief(z, cs, gullies, below, half=250.0):
    """(relief, ridge, floor, width) in m of each gully at the distances
    below (m) under its current source, means over 2 x half m down the slope;
    NaN off the grid. Relief: the median height 62 to 138 m from the axis
    less the lowest cell; width: between the points 0.1 m under the ridge"""
    from make_examples import GULLY
    nx, ny = z.shape
    x, y = (np.arange(nx) + 0.5) * cs, (np.arange(ny) + 0.5) * cs
    out = np.full((4, len(gullies), len(below)), np.nan)
    for i, (axis, head) in enumerate(gullies):
        for j, b in enumerate(below):
            at = head + GULLY['ramp'] + b
            if at + half > nx * cs:
                continue
            p = z[np.abs(x - at) < half].mean(0)
            d = np.abs(y - axis)
            ridge = np.median(p[(d > 62) & (d < 138)])
            floor = p[d < 26].min()
            wide = 0.0
            for side in (y <= axis + cs / 2, y >= axis - cs / 2):
                dd, pp = d[side], p[side]
                o = np.argsort(dd)
                dd, pp = dd[o], pp[o]
                k = np.nonzero(pp >= ridge - 0.1)[0]
                if len(k) and k[0] > 0:
                    k = k[0]
                    wide += dd[k - 1] + (dd[k] - dd[k - 1]) * (
                        ridge - 0.1 - pp[k - 1]) / (pp[k] - pp[k - 1])
            out[:, i, j] = ridge - floor, ridge, floor, wide
    return out


def gully_report(r, name, folder, path):
    """Gullied slope (14): the four surfaces that Spinelli and Field (2001)
    map, against nature. path: None or a PNG"""
    from make_examples import eel_gullies, GULLY
    cs = float(r.cellside)
    gullies = eel_gullies(cs, r.ny * cs)
    tops = np.asarray(r.abs_top, float)
    times = np.asarray(r.time, float)
    ks = [int(np.argmin(np.abs(times - t))) for t, _, _ in GULLY_TIMES]
    far = np.arange(250.0, 10000.0, 250.0)
    at = [250.0, 500.0, 1000.0, 2000.0, 3000.0, 4000.0]
    print('  relief of the gullies (m) at distances below their sources')
    print(f'  {"":26s}{"mean":>6s}{"nature":>8s}' + ''.join(
        f'{b / 1000:6g}' for b in at) + ' km   width (m)  filled')
    for k, (t, label, nature) in zip(ks, GULLY_TIMES):
        a = gully_relief(tops[k], cs, gullies, far)
        b = gully_relief(tops[k], cs, gullies, at)
        whole = np.nanmean(a[0], 1)
        print(f'  {label + f", {-t} ka ago":26s}{np.nanmean(a[0]):6.2f}'
              f'{nature:8.1f}' + ''.join(
                  f'{v:6.2f}' for v in np.nanmean(b[0], 0)) +
              f'{np.nanmean(a[3]):12.0f}'
              f'{int((whole < 0.5).sum()):6d} of {len(gullies)}')
    print('  mud between the surfaces (m): on the ridges, on the floors')
    for (k0, a0), (k1, a1) in zip(zip(ks, GULLY_TIMES),
                                  zip(ks[1:], GULLY_TIMES[1:])):
        u = gully_relief(tops[k0], cs, gullies, far)
        v = gully_relief(tops[k1], cs, gullies, far)
        print(f'  {a0[1] + " to " + a1[1]:26s}'
              f'{np.nanmean(v[1] - u[1]):6.2f}{np.nanmean(v[2] - u[2]):6.2f}')
    # heads: the least depth of today where the floor lies 0.5 m deep, about
    # what the seismic lines of the paper resolve
    x = (np.arange(r.nx) + 0.5) * cs
    y = (np.arange(r.ny) + 0.5) * cs
    for k, (t, label, _) in zip(ks, GULLY_TIMES):
        deep = []
        for axis, _ in gullies:
            d = np.abs(y - axis)
            rel = np.median(tops[k][:, (d > 62) & (d < 138)], 1) - \
                tops[k][:, d < 26].min(1)
            i = np.nonzero(rel >= 0.5)[0]
            if len(i):
                deep.append(-np.median(tops[-1][i[0], (d > 62) & (d < 138)]))
        print(f'  heads, {label:19s}{min(deep):6.0f} to {max(deep):.0f} m of '
              'water today')
    if path is None:
        return
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(13, 13.5))
    grid = fig.add_gridspec(4, 1, height_ratios=[1.25, 1.25, 1.35, 1.0])
    ext = (0, r.nx * cs / 1000, 0, r.ny * cs / 1000)
    a = fig.add_subplot(grid[0])
    # height above the ridge level: the slope itself taken away
    rel = tops[-1] - np.percentile(tops[-1], 90, axis=1)[:, None]
    im = a.imshow(rel.T, origin='lower', extent=ext, cmap='cividis',
                  vmin=-2.5, vmax=0, aspect='auto')
    c = a.contour(x / 1000, y / 1000, -tops[-1].T, colors='w',
                  levels=np.arange(300, 800, 100), linewidths=0.8)
    a.clabel(c, fmt='%d m')
    src = [(h + GULLY['ramp']) / 1000 for _, h in gullies]
    a.plot(src, [g / 1000 for g, _ in gullies], 'o', color='tab:red', ms=4)
    a.set_title('sea floor at the end: height against the ridges (m); white: '
                'water depth; red: where the currents start')
    fig.colorbar(im, ax=a, pad=0.01)
    a.set_ylabel('km along the slope')
    a.set_xlabel('km down the slope')
    a = fig.add_subplot(grid[1])
    gain = tops[ks[1]] - tops[ks[0]] - (times[ks[1]] - times[ks[0]])
    im = a.imshow(gain.T, origin='lower', extent=ext, cmap='magma', vmin=-0.6,
                  vmax=0, aspect='auto')
    a.set_title('what the currents took, 40 to 25 ka ago (m)')
    a.set_ylabel('km along the slope')
    a.set_xlabel('km down the slope')
    fig.colorbar(im, ax=a, pad=0.01)
    xs = float(np.interp(505, -tops[-1][:, 0], x))
    i = int(xs / cs)
    a = fig.add_subplot(grid[2])
    for k in range(ks[0], len(tops)):
        a.plot(y / 1000, tops[k][i], color='0.75', lw=0.5)
    for k, (t, label, _), col in zip(ks, GULLY_TIMES, (
            'tab:brown', 'tab:red', 'tab:blue', 'k')):
        a.plot(y / 1000, tops[k][i], color=col, lw=1.6)
        a.text(r.ny * cs / 1000 + 0.02, tops[k][i, -1], f'{label}\n{-t} ka',
               color=col, va='center', fontsize=9)
    a.set_xlim(0, r.ny * cs / 1000)
    a.set_xlabel('km along the slope')
    a.set_ylabel('m')
    a.set_title(' ')
    middle = a
    a = fig.add_subplot(grid[3])
    for k, (t, label, nature), col in zip(ks, GULLY_TIMES, (
            'tab:brown', 'tab:red', 'tab:blue', 'k')):
        b = gully_relief(tops[k], cs, gullies, far)[0]
        n = np.isfinite(b).sum(0)
        ok = n >= 3
        a.plot(far[ok] / 1000, np.nanmean(b[:, ok], 0), 'o-', color=col,
               ms=4, label=f'{label}, run')
        a.axhline(nature, color=col, lw=0.9, ls='--')
    a.plot([], [], 'k--', lw=0.9, label='nature: mean of each surface')
    a.legend(fontsize=9, ncol=2)
    a.set_ylim(0, 2.6)
    a.set_xlabel('km below the source of the current')
    a.set_ylabel('mean relief (m)')
    fig.tight_layout()
    box = middle.get_window_extent()
    ve = (box.height / np.ptp(middle.get_ylim())) / (box.width / (r.ny * cs))
    middle.set_title(
        f'section along the slope {x[i] / 1000:.1f} km down, 500 m of water: '
        f'a line each 1000 years; heights {ve:.0f} times too large')
    fig.savefig(path, dpi=90)
    plt.close(fig)


SECONDS_PER_KA = 1000 * 365.25 * 86400


def floodbelt_measures(r, upland=20):
    """Numbers of the run of the Mississippi near Ferriday (03) in the last
    60 km of the valley, less the 2 km at the lower edge; lengths in km,
    heights in m, shares in %. Belt: a layer with over 0.3 of sand (the river
    lays half and half, floods lay mud alone). upland: width of the uplands on
    either side"""
    from scipy.ndimage import distance_transform_edt
    cs = r.cellside / 1000
    up = round(upland / cs)
    a = slice(r.nx - round(60 / cs), r.nx - round(2 / cs))
    v = slice(up, r.ny - up)
    th, f = np.clip(r.thickness(), 0, None), r.frac[1:, 0]
    river = f > 0.3                                # (n-1, nx, ny), by step
    sand, all_ = (th * f).sum(0), th.sum(0)
    belt = (th * river).sum(0)
    cover = sand > 1.0
    # Mud on the last belt laid; infinite where there is none. A map shows a
    # belt under less than 1 m of it: levees are drawn to where they thin to
    # that (Aslan and Autin 1999, p. 808)
    over = np.full(cover.shape, np.inf)
    mud = np.zeros(cover.shape)
    for t, m in zip(th[::-1], river[::-1]):
        here = np.isinf(over) & m & (t > 0.01)
        over[here] = mud[here]
        mud += t
    widths, across = [], []
    for row in cover[a, v]:
        e = np.flatnonzero(np.diff(np.r_[0, row.astype(int), 0]))
        widths += list((e[1::2] - e[::2]) * cs)
        across.append(len(e) // 2)
    # Where the river comes anew: over 5 km from where it was a step before
    stays, last, first, jump = np.zeros(r.nx), None, np.zeros_like(cover), 0
    seen = np.zeros_like(cover)
    when = np.full(cover.shape, np.nan)
    for k, m in enumerate(river):
        if last is not None:
            far = distance_transform_edt(~last) * cs > 5
            stays += (m & far).any(1)
            first |= m & far & ~seen
        seen |= m
        when[m] = r.time[-1] - 0.5 * (r.time[k] + r.time[k + 1])
        last = m
    jump = first[a, v].sum() / max(seen[a, v].sum(), 1)
    top = r.abs_top[-1]
    high = []
    for i in range(r.nx)[a]:
        here = np.flatnonzero(river[-1][i, v])
        if len(here):
            y = np.arange(r.ny)[v]
            off = np.abs(y[:, None] - y[here][None]).min(1) * cs
            plain = top[i, v][off > 5]
            if len(plain):
                high.append(top[i, v][here].mean() - plain.mean())
    q = th[:, a, v]
    return dict(
        cover=100 * cover[a, v].mean(),
        shown=100 * (over[a, v] < 1).mean(),
        shown_half=100 * (over[a, v] < 0.5).mean(),
        shown_two=100 * (over[a, v] < 2).mean(), across=np.mean(across),
        width=np.median(widths) if widths else 0.0,
        thick=np.median(belt[a, v][cover[a, v]]) if cover[a, v].any() else 0,
        share=100 * sand[a, v].sum() / all_[a, v].sum(),
        muddy=100 * (q * (f[:, a, v] < 0.1)).sum() / q.sum(),
        plain=np.mean(all_[a, v][~cover[a, v]]) if (~cover[a, v]).any()
        else np.nan,
        courses=1 + stays[a].mean(), jump=100 * jump,
        high=np.mean(high) if high else np.nan,
        sand=sand, when=when, reach=a, valley=v)


def floodbelt_report(r, name, folder, path):
    """The belts of the Mississippi near Ferriday (03) against nature, with a
    map of the sand, a map of when the river was there last and a section
    across the valley. path: None or a PNG"""
    m = floodbelt_measures(r)
    print('  last 60 km of the valley; nature near Ferriday in the last 5 ka '
          '(Aslan and Autin 1999, unless given)')
    for label, text, nature in (
            ('valley with over 1 m of sand', f'{m["cover"]:.0f} %',
             'belts on the map, their fig. 2, about 55 % (46 to 67); it '
             'does not show buried ones'),
            ('belt under less than 0.5, 1, 2 m of mud',
             f'{m["shown_half"]:.0f}, {m["shown"]:.0f}, '
             f'{m["shown_two"]:.0f} %', 'the same map; under how much mud a '
             'belt still shows on it is not known'),
            ('courses at one place', f'{m["courses"]:.1f}', '3'),
            ('belts side by side', f'{m["across"]:.1f}', '3'),
            ('width of a belt', f'{m["width"]:.0f} km',
             '5 to 10 km simple, 10 to 15 km complex'),
            ('thickness of the belt', f'{m["thick"]:.0f} m',
             '20 to 30 m (the pools of the bends)'),
            ('share of sand in the fill', f'{m["share"]:.0f} %', 'not known'),
            ('layers of mud (under 10 % sand)', f'{m["muddy"]:.0f} % of the '
             'fill', 'not known'),
            ('mud where there is no belt', f'{m["plain"]:.1f} m',
             '5 to 10 m (the sinking is set to it)'),
            ('river above the plain over 5 km away', f'{m["high"]:.1f} m',
             'crests of the levees 4.6 m (Saucier 1994)'),
            ('belt first reached by a jump', f'{m["jump"]:.0f} %',
             'not known')):
        print(f'  {label:40s} {text:14s} nature: {nature}')
    if path is None:
        return
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    cs = r.cellside / 1000
    x, y = np.arange(r.nx) * cs, np.arange(r.ny) * cs
    ext = (0, r.nx * cs, 0, r.ny * cs)
    fig, ax = plt.subplots(3, 1, figsize=(12, 17),
                           gridspec_kw=dict(height_ratios=[1, 1, 0.9]))
    i = r.nx - round(30 / cs)
    for a, v, title, kw in (
            (ax[0], np.where(m['sand'] > 1, m['sand'], np.nan),
             'Sand laid in 5,000 years (m; white: under 1 m)',
             dict(cmap='YlOrBr', vmin=0, vmax=12)),
            (ax[1], m['when'], 'The river was here last ... thousand years '
             'before the end (white: never)', dict(cmap='viridis', vmin=0,
                                                   vmax=5))):
        im = a.imshow(v.T, origin='lower', extent=ext, aspect='equal', **kw)
        fig.colorbar(im, ax=a)
        a.axvline(x[i], color='k', lw=0.8, ls='--')
        for q in (m['valley'].start, m['valley'].stop):
            a.axhline(q * cs, color='0.4', lw=0.6)
        a.axvline(m['reach'].start * cs, color='0.4', lw=0.6)
        a.set_title(title, fontsize=10)
        a.set_ylabel('km')
    ax[1].set_xlabel('km (the river flows to the right; the numbers are for '
                     'the part right of the grey line)')
    part = np.clip(r.frac[1:, 0, i] / 0.5, 0, 1)[..., None]
    _section(ax[2], r, y, r.surf[:, i], part * np.array([0.91, 0.72, 0.29]) +
             (1 - part) * np.array([0.42, 0.50, 0.45]), 'Section at '
             'the dashed line, seen down the river: belts (yellow), mud '
             '(grey)')
    ax[2].set_xlim(y[-1], y[0])
    ax[2].set_ylim(np.nanmin(r.surf[0][i, m['valley']]) - 3,
                   np.nanmax(r.surf[-1][i, m['valley']]) + 4)
    fig.tight_layout()
    fig.savefig(path, dpi=100)
    plt.close(fig)


def valley_measures(r, supply, low):
    """Numbers of the Gironde run (21). supply: gravel, sand and mud of the
    river (m3/s with pores); low: half of the tidal range (m). Lengths in
    km, volumes in km3"""
    from make_examples import _gironde
    cs = r.cellside / 1000
    x = np.arange(r.nx)[:, None] * cs * np.ones((1, r.ny))
    y = np.ones((r.nx, 1)) * np.arange(r.ny)[None, :] * cs
    up = 130.5 - x                                 # km inland of the mouth
    inside = _gironde(x, y - 75)[1]
    fill = inside & (up > 0) & (up <= 115)         # mouth to the bayline
    t = np.array([float(v) for v in r.time])
    rate = np.array(supply) * SECONDS_PER_KA / 1e9          # km3/ka
    tops = np.array(r.abs_top)

    def laid(k, m):
        """River gravel, sand and mud lying in m at step k (km3)"""
        s = np.minimum.accumulate(tops[k::-1], axis=0)[::-1]
        th = np.diff(s, axis=0)
        return (th[:, None] * r.frac[1:k + 1, 1:])[..., m].sum(
            axis=(0, 2)) * cs * cs / 1000

    end, late = len(t) - 1, int(np.argmin(np.abs(t + 4)))
    out = {'supply': rate * (t[-1] - t[0]), 'time': t}
    for key, m in (('valley', fill), ('inland', up > 115),
                   ('beside', ~inside & (up > 0) & (up <= 115)),
                   ('shelf', up <= 0)):
        now, then = laid(end, m), laid(late, m)
        out[key] = now / out['supply'] * 100
        out[key + ' all'] = now.sum() / out['supply'].sum() * 100
        out[key + ' late'] = (now - then) / (rate * (t[-1] - t[late])) * 100
        out[key + ' late all'] = (now - then).sum() / (
            rate.sum() * (t[-1] - t[late])) * 100
    wet = np.array([tops[k] < r.sea[k] for k in range(len(t))])
    reach = {'0-80 km': fill & (up <= 80), '80-115 km': fill & (up > 80)}
    for key, m in reach.items():
        out['open ' + key] = [(w & m).sum() * cs * cs for w in wet]
        out['deep ' + key] = ((tops[-1] < r.sea[-1] - low) & m).sum() * \
            cs * cs
    # Along the valley: deepest node of the start in each section
    rows = []
    for d in (2, 10, 20, 40, 60, 75, 95, 115):
        i = int(np.argmin(np.abs(up[:, 0] - d)))
        j = int(np.where(inside[i], tops[0][i], np.inf).argmin())
        th = np.clip(r.thickness()[:, i, j], 0, None)
        mud, tot = r.frac[1:, 3, i, j], th.sum()
        muddy = np.nonzero((mud > 0.6) & (th > 0.01))[0]
        first = muddy[0] if len(muddy) else len(th)
        base = r.surf[0][i, j]
        flood = [k for k in range(1, len(t)) if base < r.sea[k] and
                 tops[k][i, j] < r.sea[k]]
        mix = (th[:, None] * r.frac[1:, :, i, j]).sum(0) / max(tot, 1e-9)
        w = inside[i]
        rows.append(dict(
            km=d, start=tops[0][i, j], cut=tops[0][i, j] - base, fill=tot,
            coarse=th[:first].sum(), mix=mix * 100,
            late=th[late:].sum(), end=tops[-1][i, j],
            mean=np.clip(tops[-1] - r.surf[0], 0, None)[i][w].mean(),
            open=(wet[-1][i] & w).sum() / w.sum() * 100,
            flood=t[flood[0]] if flood else np.nan))
    out['rows'] = rows
    # Front of the bayhead delta: going seaward from the bayline, the first
    # section from where more than half of the valley is under water over
    # 6 km
    share = np.array([(wet[-1][i] & fill[i]).sum() / max(fill[i].sum(), 1)
                      for i in range(r.nx)])
    n = int(round(6 / cs))
    out['front'] = np.nan
    for i in np.nonzero(fill.any(axis=1))[0]:
        if up[i, 0] >= 6 and (share[i:i + n] > 0.5).all():
            out['front'] = float(up[i, 0])
            break
    return out


def valley_report(r, name, folder, path):
    """The fill of the Gironde valley (21) against nature: how much of the
    river's gravel, sand and mud stays, the open estuary, the fill along
    the valley and the delta at its head. path: None or a PNG"""
    import tomllib
    with open(os.path.join(HERE, name, 'run.toml'), 'rb') as f:
        run = tomllib.load(f)
    src = run['channel'][0]['sources'][0][4:]
    low = run.get('tide', {}).get('range', 0) / 2
    m = valley_measures(r, src, low)
    s = m['supply']
    print(f'  river: {s.sum():.1f} km3 with pores (gravel {s[0]:.1f}, sand '
          f'{s[1]:.1f}, mud {s[2]:.1f})')
    print('  where it lies at the end, % of the supply: all (gravel, sand, '
          'mud); and of what came in the last 4 ka')
    for key, label in (('valley', 'valley, mouth to bayline'),
                       ('inland', 'inland of the bayline'),
                       ('beside', 'beside the valley'),
                       ('shelf', 'shelf')):
        print(f'  {label:26s}' + ';'.join(
            f' {m[key + e + " all"]:5.1f} (' + ', '.join(
                f'{v:.0f}' for v in m[key + e]) + ')' for e in ('', ' late')))
    print('  nature today: all of the sand and about 75 % (Allen and '
          'Posamentier 1993) or 40 % (Kapsimalis et al. 2004) of the fines '
          'stay in the estuary')
    t = m['time']
    print('  open water in the valley (km2), nature about 560 today:')
    for key in ('0-80 km', '80-115 km'):
        print(f'  {key:12s}' + ', '.join(
            f'{-v:g} ka {m["open " + key][int(np.argmin(np.abs(t - v)))]:.0f}'
            for v in (-10, -8, -6, -4, -2, 0)) +
              f'; below low water today {m["deep " + key]:.0f}')
    print('  along the valley, at its deepest node of the start (m): floor '
          'at the start, cut deeper, fill (since 4 ka), river bed at its '
          'base (layers of up to 60 % mud), gravel/sand/mud of the fill '
          '(%), surface at the end; mean fill and open part (%) of the '
          'section; first under the sea (ka)')
    for q in m['rows']:
        print(f'  {q["km"]:4d} km {q["start"]:6.1f} {q["cut"]:5.1f} '
              f'{q["fill"]:5.1f} ({q["late"]:4.1f}) {q["coarse"]:5.1f}  ' +
              '/'.join(f'{v:.0f}' for v in q['mix'][1:]) +
              f'  {q["end"]:6.1f};  {q["mean"]:5.1f} {q["open"]:4.0f} %; '
              f'{q["flood"]:g}')
    print(f'  front of the bayhead delta (half of the valley filled): '
          f'{m["front"]:.0f} km from the mouth')
    tide = _maps_of(folder, ['TIDE_VELOCITY_MAP'])
    tide = tide.get('TIDE_VELOCITY_MAP') if tide else None
    cs = r.cellside / 1000
    up = 130.5 - np.arange(r.nx) * cs
    if tide is not None and len(tide):
        print('  peak tidal current at the end, strongest in the section '
              '(m/s): ' + ', '.join(
                  f'{d} km {np.asarray(tide[-1])[np.argmin(np.abs(up - d))].max():.2f}'
                  for d in (-10, 2, 20, 40, 60)))
    if path is None:
        return
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    ext = (up[0], up[-1], 0, r.ny * cs)
    fig = plt.figure(figsize=(14, 10))
    gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, 1.4])
    total = r.surf[-1] - r.surf[0]
    k4 = int(np.argmin(np.abs(t + 4)))
    for pos, v, lines, title, kw in (
            (gs[0, 0], r.abs_top[0], r.abs_top[0] - r.sea[1],
             'surface at 18 ka BP (m); line: the shore',
             dict(cmap='terrain', vmin=-120, vmax=60)),
            (gs[0, 1], r.abs_top[-1], r.abs_top[-1],
             'surface today (m); line: the shore',
             dict(cmap='terrain', vmin=-120, vmax=60)),
            (gs[1, 0], total, r.abs_top[-1], 'thickness of the fill (m)',
             dict(cmap='viridis', vmin=0, vmax=40)),
            (gs[1, 1], r.abs_top[-1] - r.abs_top[k4], r.abs_top[-1],
             'change of the surface since 4 ka BP (m)',
             dict(cmap='RdBu', vmin=-15, vmax=15))):
        a = fig.add_subplot(pos)
        im = a.imshow(v.T, origin='lower', extent=ext, aspect='auto', **kw)
        a.contour(up, np.arange(r.ny) * cs, lines.T, levels=[0],
                  colors='k', linewidths=0.6)
        a.set_ylim(40, 110)
        a.set_title(title, fontsize=9)
        a.set_xlabel('km inland of the mouth')
        fig.colorbar(im, ax=a)
    a = fig.add_subplot(gs[2, :])
    j = int(round(75 / cs))
    _section(a, r, up, r.surf[:, :, j], colours(r)[:, :, j],
             'Section along the axis of the valley (m)')
    a.set_xlim(120, -100)
    a.set_ylim(-130, 25)
    a.set_xlabel('km inland of the mouth')
    fig.tight_layout()
    fig.savefig(path, dpi=100)
    plt.close(fig)


def coupling_report(r, name, folder, path):
    """Platform on an active fault block (106) with each coupling left out
    in turn (variants no_fault, no_compaction, no_flexure, none): per run
    what each factory made, the deposit, the water depth at the end and
    the share kept up (under 10 m of water) or drowned (over 30 m) on the
    footwall (x < 6 km) and the hanging wall (x > 6 km), the euphotic share
    of the deposit; and coupling.png (west-east section through the middle
    of each run)"""
    import re
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    runs = [('all on', r, folder)]
    for v, label in (('no_fault', 'no fault'),
                     ('no_compaction', 'no compaction'),
                     ('no_flexure', 'no flexure'), ('none', 'none')):
        res = os.path.join(folder, v, 'result.gridb')
        if os.path.exists(res):
            runs.append((label, Result(res), os.path.join(folder, v)))
    a2 = r.cellside ** 2
    x = (np.arange(r.nx) + 0.5) * r.cellside / 1000.0
    fw = x < 6.0
    print('  run            made euph/olig/aph (km3)  deposit  '
          'footwall: water, kept up, drowned, euphotic | hanging wall: '
          'same')
    fig, ax = plt.subplots(2, 1, figsize=(11, 7), sharex=True)
    for label, rr, fo in runs:
        log = open(os.path.join(fo, 'run.log')).read()
        made = [float(v) for v in re.findall(
            r'carbonate platform, \w+: ([0-9.eE+-]+) km3', log)]
        sea = float(np.asarray(rr.sea, np.float64)[-1])
        top = rr.surf[-1]
        base = rr.surf[0]
        th = top - base
        water = sea - top
        # deposit by sediment: thickness-weighted fractions of the layers
        lay = np.diff(rr.surf, axis=0)                    # (n-1, nx, ny)
        sed = (rr.frac[1:] * lay[:, None]).sum(axis=0)    # (nsed, nx, ny)
        txt = []
        for side in (fw, ~fw):
            w = water[side]
            e = sed[0][side].sum() / max(sed[:, side].sum(), 1e-30)
            txt.append(f'{w.mean():5.1f} m, {(w < 10).mean():.2f}, '
                       f'{(w > 30).mean():.2f}, {e:.2f}')
        print(f'  {label:14s} ' + '/'.join(f'{v:.3f}' for v in made) +
              f'   {th.sum() * a2 / 1e9:.3f}   ' + ' | '.join(txt))
        j = rr.ny // 2
        ax[0].plot(x, top[:, j], label=f'{label}: top')
        ax[0].plot(x, base[:, j], ':', color=ax[0].lines[-1].get_color())
        ax[1].plot(x, water[:, j], label=label)
    ax[0].axhline(float(np.asarray(r.sea, np.float64)[-1]), color='b',
                  lw=0.6)
    ax[0].axvline(6.0, color='k', lw=0.6)
    ax[0].set_ylabel('elevation (m)')
    ax[0].set_title('section at y = middle: top (solid) and base of the '
                    'deposit (dotted) at the end; fault at x = 6 km')
    ax[0].legend(fontsize=7, ncol=5)
    ax[1].set_ylabel('water depth at the end (m)')
    ax[1].set_xlabel('x (km)')
    ax[1].legend(fontsize=7, ncol=5)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def horst_report(r, name, folder, path):
    """Current-swept platform on a horst (101), after Masiero et al. (2020,
    Model run 1): where the made and the carried sediment lie (windward
    basin x < -3 km, horst top, leeward basin x > 3 km), the current and
    gravity-flow deposits, the reef on the windward and leeward crests,
    and horst.png (section west-east through the middle row by dominant
    sediment; map of the carried deposit)"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    cfg = _run_config(name)
    F = cfg.platform.factories
    m = _maps_of(folder, ['CARB_CARRIED', 'CARB_GRAVITY'])
    a2 = r.cellside ** 2
    cur = np.sum(m['CARB_CARRIED'], axis=0) if m['CARB_CARRIED'] else 0
    grv = np.sum(m['CARB_GRAVITY'], axis=0) if m['CARB_GRAVITY'] else 0
    th = np.clip(r.thickness(), 0, None)
    ns = r.frac.shape[1]
    frac = r.frac[1:, :ns]
    dep = (th[:, None] * frac).sum(axis=0)          # (ns, nx, ny)
    nx, jy = r.nx, r.ny // 2
    xx = (np.arange(nx) + 0.5) * r.cellside / 1000 - nx * r.cellside / 2000
    zones = (('windward basin (x < -3 km)', xx < -3),
             ('horst top', np.abs(xx) <= 3),
             ('leeward basin (x > 3 km)', xx > 3))
    names = [f.name for f in F] + [f'carried {f.name}' for f in F]
    for lab, sel in zones:
        v = dep[:, sel].sum(axis=(1, 2)) * a2 / 1e9
        print(f'  {lab}: {v.sum():.3f} km3 (' + ', '.join(
            f'{n} {x:.3f}' for n, x in zip(names, v)) + ')')
    for lab, sel in zones:
        print(f'  {lab}: laid by currents '
              f'{np.sum(cur[sel]) * a2 / 1e9:.3f} km3, by gravity flows '
              f'{np.sum(grv[sel]) * a2 / 1e9:.3f} km3')
    for lab, sel in (('windward crest (-3 to -2 km)', (xx >= -3) & (xx < -2)),
                     ('leeward crest (2 to 3 km)', (xx > 2) & (xx <= 3))):
        v = dep[:, sel].sum(axis=(1, 2))
        print(f'  {lab}: reef share of the deposit {v[0] / v.sum():.3f}, '
              f'thickness {v.sum() / sel.sum() / r.ny:.1f} m')
    tops = np.array([a.astype(np.float64) for a in r.abs_top])
    fig, ax = plt.subplots(1, 2, figsize=(15, 5),
                           gridspec_kw={'width_ratios': [2.2, 1]})
    cols = ['#d95f02', '#1b9e77', '#7570b3', '#fdb863', '#a6dba0',
            '#c2a5cf']
    nb = max(1, (len(r.time) - 1) // 60)
    for k in range(0, len(r.time) - 1, nb):
        sl = slice(k, k + nb)
        t_ = th[sl, :, jy].sum(axis=0)
        f_ = (th[sl, None, :, jy] * frac[sl, :, :, jy]).sum(axis=0)
        dom = np.argmax(f_, axis=0)
        bot = tops[-1][:, jy] - th[k:, :, jy].sum(axis=0)
        for i in range(ns):
            s_ = (dom == i) & (t_ > 0)
            ax[0].bar(xx[s_], t_[s_], bottom=bot[s_],
                      width=r.cellside / 1000, color=cols[i % 6],
                      linewidth=0)
    ax[0].plot(xx, tops[-1][:, jy], 'k', lw=0.8)
    from matplotlib.patches import Patch
    ax[0].legend(handles=[Patch(color=cols[i % 6], label=n)
                          for i, n in enumerate(names)], fontsize=7,
                 loc='lower left', ncol=2)
    ax[0].set_xlabel('x (km; the current goes to +x)')
    ax[0].set_ylabel('elevation (m)')
    ax[0].set_title('west-east section, middle row: dominant sediment')
    car = dep[len(F):].sum(axis=0)
    im = ax[1].imshow(car.T, origin='lower', cmap='viridis',
                      extent=[xx[0], xx[-1], 0, r.ny * r.cellside / 1000])
    fig.colorbar(im, ax=ax[1], label='carried deposit (m)')
    ax[1].set_xlabel('x (km)')
    ax[1].set_ylabel('y (km)')
    ax[1].set_title('carried sediment')
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def backstep_report(r, name, folder, path):
    """Backstepping isolated platform (102), our own case with the forcing
    and factories of Wang, Burgess and Rankey (2026): the platform top
    through time from
    carbonate_platform_top.csv (number of connected areas, largest area,
    its centroid), the backstepping time, distance and metric, and
    backstep.png (areas and largest area through time; section south-north
    through the middle column by dominant sediment)"""
    import csv
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from sedarch.carbonatePlatform import trajectory as tj
    rows = list(csv.DictReader(open(os.path.join(folder,
                                                 'carbonate_platform_top.csv'))))
    t = np.array([float(x['time_ka']) for x in rows])
    n = np.array([int(x['areas']) for x in rows])
    a = np.array([float(x['largest_km2'] or 'nan') for x in rows])
    cx = np.array([float(x['centroid_x_m'] or 'nan') for x in rows])
    cy = np.array([float(x['centroid_y_m'] or 'nan') for x in rows])
    a = np.where(n > 0, a, np.nan)
    dt = np.mean(np.diff(t)) / 1000.0
    cs = r.cellside
    bst, ti, bsd, di, bsm = tj.backstepping(a, cx / cs, cy / cs, dt, r.nx,
                                            r.ny, (cs / 1000.0) ** 2)
    alive = np.nonzero(n > 0)[0]
    end = t[alive[-1]] if len(alive) else float('nan')
    print(f'  platform top: largest area {a[0]:.1f} km2 at {t[0]:g} ka, '
          f'most areas {n.max()} (at {t[np.argmax(n)]:g} ka), last top at '
          f'{end:g} ka')
    for k in (500, 1000, 1500, 2000, 2500, 3000):
        i = np.argmin(np.abs(t - k))
        print(f'    {t[i]:g} ka: {n[i]} areas, largest {a[i]:.2f} km2')
    print(f'  backstepping time BsT {bst:.1f} km2/My (at {t[ti]:g} ka), '
          f'distance BsD {bsd:.2f} cells (net move of the top), metric '
          f'BsM {bsm:.4f}')
    th = np.clip(r.thickness(), 0, None)
    ns = r.frac.shape[1]
    frac = r.frac[1:, :ns]
    tops = np.array([x.astype(np.float64) for x in r.abs_top])
    ix = r.nx // 2
    yy = (np.arange(r.ny) + 0.5) * cs / 1000
    cfg = _run_config(name)
    F = cfg.platform.factories
    names = [f.name for f in F] + [f'carried {f.name}' for f in F]
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.6),
                           gridspec_kw={'width_ratios': [1, 1, 1.6]})
    ax[0].plot(t / 1000, n, 'k', lw=1)
    ax[0].set_xlabel('time (My)')
    ax[0].set_ylabel('connected platform-top areas')
    ax[1].plot(t / 1000, a, 'k', lw=1)
    ax[1].axvline(t[ti] / 1000, color='r', lw=0.8, ls='--')
    ax[1].set_xlabel('time (My)')
    ax[1].set_ylabel('largest platform-top area (km2)')
    ax[1].set_title(f'BsT {bst:.0f} km2/My, BsD {bsd:.1f} cells, '
                    f'BsM {bsm:.3f}', fontsize=9)
    cols = ['#d95f02', '#1b9e77', '#7570b3', '#fdb863', '#a6dba0',
            '#c2a5cf']
    nb = max(1, (len(r.time) - 1) // 60)
    for k in range(0, len(r.time) - 1, nb):
        sl = slice(k, k + nb)
        t_ = th[sl, ix, :].sum(axis=0)
        f_ = (th[sl, None, ix, :] * frac[sl, :, ix, :]).sum(axis=0)
        dom = np.argmax(f_, axis=0)
        bot = tops[-1][ix, :] - th[k:, ix, :].sum(axis=0)
        for i in range(ns):
            s_ = (dom == i) & (t_ > 0)
            ax[2].bar(yy[s_], t_[s_], bottom=bot[s_], width=cs / 1000,
                      color=cols[i % 6], linewidth=0)
    ax[2].plot(yy, tops[-1][ix, :], 'k', lw=0.8)
    from matplotlib.patches import Patch
    ax[2].legend(handles=[Patch(color=cols[i % 6], label=x)
                          for i, x in enumerate(names)], fontsize=7,
                 loc='lower center', ncol=2)
    ax[2].set_xlabel('y (km; the current goes to +y)')
    ax[2].set_ylabel('elevation (m)')
    ax[2].set_title('section through x = 5 km: dominant sediment')
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def shelf_report(r, name, folder, path):
    """Mixed shelf lagoon (104): what is laid by class in zones across
    the shelf (coastal plain, inner and outer lagoon, margin and slope),
    the mean carbonate supply share and clastic share of each zone, the
    soil (CARB_SOIL: thickness altered in each column over all its
    exposures), and shelf.png (section along the middle row by dominant
    class; supply share and soil across the shelf)"""
    import re
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    m = _step_maps(folder, ['CARB_SUPPLY', 'CARB_SOIL'])
    sup = np.array(m['CARB_SUPPLY'])
    soil = np.array(m['CARB_SOIL'][-1]) if m['CARB_SOIL'] else None
    sea = np.asarray(r.sea, np.float64)
    tops = np.array([a.astype(np.float64) for a in r.abs_top])
    a2 = r.cellside ** 2
    x = (np.arange(r.nx) + 0.5) * r.cellside / 1000
    th = np.clip(r.thickness(), 0, None)
    frac = r.frac[1:]
    names = ['euphotic', 'oligophotic', 'aphotic', 'mud']
    zones = ((0, 3.3, 'coastal plain 0-3.3 km'),
             (3.3, 6.9, 'inner lagoon 3.3-6.9 km'),
             (6.9, 10.5, 'outer lagoon 6.9-10.5 km'),
             (10.5, 15.0, 'margin and slope 10.5-15 km'))
    n = min(len(sup), len(tops) - 1)
    wet = (sea[1:n + 1, None, None] - tops[:n]) > 0
    for lo, hi, lab in zones:
        b = (x >= lo) & (x < hi)
        vol = (th[:, None, b] * frac[:, :4, b]).sum(axis=(0, 2, 3)) * a2 / 1e9
        carb = vol[:3].sum()
        sw = sup[:n, b][wet[:, b]] if n else np.zeros(0)
        print(f'  {lab}: ' + ', '.join(f'{k} {v:.4f}' for k, v in
                                       zip(names, vol)) +
              f' km3; clastic share {vol[3] / max(vol.sum(), 1e-30):.2f}, '
              f'carbonate {carb:.4f} km3, mean supply share on wet nodes '
              f'{sw.mean() if sw.size else float("nan"):.2f}' +
              (f', soil {soil[b].sum() * a2 / 1e9:.4f} km3 (max '
               f'{soil[b].max():.2f} m)' if soil is not None else ''))
    log = open(os.path.join(folder, 'run.log')).read()
    for pat in (r'siliciclastic accumulation up to [0-9.eE+-]+ m/ka',
                r'[0-9.eE+-]+ km3 not made for want of carbonate supply',
                r'[0-9.eE+-]+ km3 altered to soil'):
        mm = re.search(pat, log)
        if mm:
            print('  ' + mm.group(0))
    fig, ax = plt.subplots(2, 1, figsize=(13, 7.5),
                           gridspec_kw={'height_ratios': [3, 1.2]})
    jy = r.ny // 2
    cols = ['#d95f02', '#1b9e77', '#7570b3', '#a6761d']
    nb = max(1, (len(r.time) - 1) // 50)
    for k in range(0, len(r.time) - 1, nb):
        sl = slice(k, k + nb)
        t_ = th[sl, :, jy].sum(axis=0)
        f_ = (th[sl, None, :, jy] * frac[sl, :4, :, jy]).sum(axis=0)
        dom = np.argmax(f_, axis=0)
        bot = tops[-1][:, jy] - th[k:, :, jy].sum(axis=0)
        for i in range(len(names)):
            sel = (dom == i) & (t_ > 0)
            ax[0].bar(x[sel], t_[sel], bottom=bot[sel],
                      width=r.cellside / 1000, color=cols[i], linewidth=0)
    ax[0].plot(x, tops[0][:, jy], 'k:', lw=0.8, label='initial floor')
    ax[0].axhline(sea[-1], color='tab:blue', lw=0.8, label='final sea level')
    for i, k in enumerate(names):
        ax[0].bar([np.nan], [0], color=cols[i], label=k)
    ax[0].set_ylim(-40, 25)
    ax[0].set_ylabel('elevation (m)')
    ax[0].legend(loc='upper right', fontsize=8, ncol=4)
    ax[0].set_title(f'{name}: section along the middle row, dominant '
                    'class of each 10 ka')
    if n:
        ax[1].plot(x, sup[n - 1][:, jy], label='at the end')
        ax[1].plot(x, sup[:n].mean(axis=0)[:, jy], label='mean over the run')
    ax[1].set_xlabel('x (km)')
    ax[1].set_ylabel('supply share c')
    ax[1].set_ylim(0, 1.05)
    ax[1].legend(fontsize=8, loc='lower left')
    if soil is not None:
        a2x = ax[1].twinx()
        a2x.plot(x, soil[:, jy], color='#e6ab02', label='soil in the column')
        a2x.set_ylabel('soil altered (m, all exposures)')
        a2x.legend(fontsize=8, loc='lower right')
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def ramp_report(r, name, folder, path):
    """Carbonate ramp with an active layer (94), the baseline run of
    CarboKitten: the mass of the active layer (made + taken back = settled
    + loose), the loose layer against (r + P) t / ln 2, where the
    sediment is made and where it settles by water depth, the flank of the
    platform, and ramp.png (section along the middle row with the
    dominant sediment of the layers, made against net deposit by
    depth)"""
    import math
    import re
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    cfg = _run_config(name)
    ps = cfg.platform
    F = ps.factories
    keys = [f'CARB_{f.name.upper()}' for f in F] + ['CARB_SETTLED',
                                                    'CARB_ACTIVE_LAYER']
    m = _maps_of(folder, keys)
    made = np.array([m[k] for k in keys[:len(F)]]).sum(axis=0)[1:]
    settled = np.array(m['CARB_SETTLED'])[1:]
    loose = np.array(m['CARB_ACTIVE_LAYER'])[1:]
    sea = np.asarray(r.sea, np.float64)
    tops = np.array([a.astype(np.float64) for a in r.abs_top])
    dt = float(r.time[1] - r.time[0])
    a2 = r.cellside ** 2
    log = open(os.path.join(folder, 'run.log')).read()
    mm = re.search(r'taken back ([0-9.eE+-]+) km3, settled ([0-9.eE+-]+) '
                   r'km3, loose at the end ([0-9.eE+-]+) km3', log)
    prod = sum(float(x) for x in re.findall(
        r'carbonate platform, \w+: ([0-9.eE+-]+) km3', log))
    tb, st, lo = (float(x) for x in mm.groups())
    print(f'  active layer: made {prod:.4f} + taken back {tb:.4f} = '
          f'{prod + tb:.4f} km3; settled {st:.4f} + loose {lo:.5f} = '
          f'{st + lo:.4f} km3 (difference {(prod + tb - st - lo):.1e})')
    ml = re.search(r'active layer: least loose value ([0-9.eE+-]+) m', log)
    if ml:
        print(f'  {ps.transport_solver} active layer: least loose value '
              f'{float(ml.group(1)):.3g} m')
    # the loose layer against (r + P) t / ln 2 where the floor is wet
    wd = sea[1:, None, None] - tops[1:]
    wet = wd > 0
    lam = math.log(2) / ps.settling_half_life
    want = (ps.breakdown_rate + made / dt) / lam
    k = slice(len(loose) // 2, None)
    print(f'  loose layer in the second half, wet nodes: mean '
          f'{loose[k][wet[k]].mean() * 1000:.1f} mm against '
          f'(r + P) t / ln 2 {want[k][wet[k]].mean() * 1000:.1f} mm '
          f'(r t / ln 2 alone {ps.breakdown_rate / lam * 1000:.1f} mm); '
          f'D = d C: ' + ', '.join(
              f'{f.name} {f.slope_transport * loose[k][wet[k]].mean():.0f}'
              for f in F) + ' m2/ka')
    # where it is made and where it settles, by water depth at the start
    wd0 = sea[:-1, None, None] - tops[:-1]
    zones = ((-1e9, 0, 'dry'), (0, 10, '0-10 m'), (10, 30, '10-30 m'),
             (30, 60, '30-60 m'), (60, 1e9, '> 60 m'))
    net = np.diff(tops, axis=0)       # settled less taken back
    rows = []
    for lo_, hi, lab in zones:
        b = (wd0 > lo_) & (wd0 <= hi)
        rows.append((lab, made[b].sum() * a2 / 1e9,
                     net[b].sum() * a2 / 1e9))
    print('  made / net deposit by water depth (km3): ' + '; '.join(
        f'{lab} {a:.4f} / {b:.4f}' for lab, a, b in rows))
    # the flank: steepest dip along x (mean over y) at the start and end
    g0 = np.degrees(np.arctan(np.abs(np.diff(tops[0], axis=0)) /
                              r.cellside)).max(axis=0).mean()
    g1 = np.degrees(np.arctan(np.abs(np.diff(tops[-1], axis=0)) /
                              r.cellside)).max(axis=0).mean()
    ib = np.argmax(np.abs(np.diff(tops[-1], axis=0)), axis=0)
    xb = (ib.mean() + 1) * r.cellside / 1000
    wdend = sea[-1] - tops[-1]
    print(f'  steepest dip: start {g0:.2f} deg, end {g1:.2f} deg (mean '
          f'over the rows) at x = {xb:.1f} km; water at the end '
          f'{wdend[0].mean():.1f} m at the landward edge, '
          f'{wdend[:int(ib.mean())].mean():.1f} m on the platform top, '
          f'{wdend[-1].mean():.0f} m at the far edge')
    th = np.clip(r.thickness(), 0, None)
    frac = r.frac[1:]
    vol = (th[:, None] * frac[:, :len(F)]).sum(axis=(0, 2, 3)) * a2 / 1e9
    print('  deposit by sediment: ' + ', '.join(
        f'{f.name} {v:.4f} km3' for f, v in zip(F, vol)))
    # figure
    fig, ax = plt.subplots(1, 2, figsize=(15, 4.6),
                           gridspec_kw={'width_ratios': [3, 1.3]})
    xx = (np.arange(r.nx) + 0.5) * r.cellside / 1000
    jy = r.ny // 2
    cols = ['#d95f02', '#1b9e77', '#7570b3', '#e7298a']
    nb = max(1, (len(r.time) - 1) // 50)
    final = np.array([a.astype(np.float64) for a in r.abs_top])
    for k in range(0, len(r.time) - 1, nb):
        sl = slice(k, k + nb)
        t_ = th[sl, :, jy].sum(axis=0)
        f_ = (th[sl, None, :, jy] * frac[sl, :len(F), :, jy]).sum(axis=0)
        dom = np.argmax(f_, axis=0)
        bot = final[-1][:, jy] - th[k:, :, jy].sum(axis=0)
        for i in range(len(F)):
            sel = (dom == i) & (t_ > 0)
            ax[0].bar(xx[sel], t_[sel], bottom=bot[sel],
                      width=r.cellside / 1000, color=cols[i % 4],
                      linewidth=0)
    ax[0].plot(xx, tops[0][:, jy], 'k', lw=0.8)
    ax[0].plot(xx, tops[-1][:, jy], 'k', lw=0.8)
    ax[0].axhline(float(sea[-1]), color='b', lw=0.6)
    from matplotlib.patches import Patch
    ax[0].legend(handles=[Patch(color=cols[i % 4], label=f.name)
                          for i, f in enumerate(F)],
                 loc='lower left', fontsize=8)
    ax[0].set_xlabel('x (km)')
    ax[0].set_ylabel('elevation (m)')
    ax[0].set_title(f'section at y = {jy * r.cellside / 1000:g} km '
                    f'(dominant sediment, packages of {nb * dt:g} ka)')
    lab = [a for a, _, _ in rows]
    xz = np.arange(len(rows))
    ax[1].bar(xz - 0.2, [a for _, a, _ in rows], 0.4, label='made',
              color='#999999')
    ax[1].bar(xz + 0.2, [b for _, _, b in rows], 0.4, label='net deposit',
              color='#3366aa')
    ax[1].set_xticks(xz)
    ax[1].set_xticklabels(lab, fontsize=8)
    ax[1].set_ylabel('km3 over the run')
    ax[1].set_title('by water depth at the start of the step')
    ax[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def atoll_report(r, name, folder, path):
    """Trade-wind atoll (95), our own set-up: the active-layer mass, the
    sea-level lows (dry share, dormant factories), and the asymmetry the
    westward drift makes: the deposit, the steepest dip and the sediment
    of the windward (east) and leeward (west) halves, and how far the
    platform top (water < 20 m at the last highstand) reaches each way;
    atoll.png (section west-east through the centre, water depth at the
    last highstand)"""
    import re
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    cfg = _run_config(name)
    F = cfg.platform.factories
    m = _maps_of(folder, ['CARB_OCCUPANT'])
    occ = np.array(m['CARB_OCCUPANT'])
    sea = np.asarray(r.sea, np.float64)
    tops = np.array([a.astype(np.float64) for a in r.abs_top])
    a2 = r.cellside ** 2
    log = open(os.path.join(folder, 'run.log')).read()
    mm = re.search(r'taken back ([0-9.eE+-]+) km3, settled ([0-9.eE+-]+) '
                   r'km3, loose at the end ([0-9.eE+-]+) km3', log)
    prod = sum(float(x) for x in re.findall(
        r'carbonate platform, \w+: ([0-9.eE+-]+) km3', log))
    tb, st, lo = (float(x) for x in mm.groups())
    print(f'  active layer: made {prod:.4f} + taken back {tb:.4f} = '
          f'{prod + tb:.4f} km3; settled {st:.4f} + loose {lo:.5f} = '
          f'{st + lo:.4f} km3')
    # sea-level lows: dry share and dormancy
    dry = (sea[:-1, None, None] - tops[:-1]) <= 0.001
    kept = (occ[1:] == occ[:-1])[dry]
    lows = [k for k in range(1, len(sea) - 1)
            if sea[k] <= sea[k - 1] and sea[k] < sea[k + 1]]
    print('  sea-level lows (ka: sea m, dry share): ' + ', '.join(
        f'{float(r.time[k]):g}: {sea[k]:.0f}, '
        f'{((sea[k] - tops[k]) <= 0.001).mean():.2f}' for k in lows))
    print(f'  dry node-steps {int(dry.sum())}; {kept.mean():.3f} keep '
          'their factory (dormant)')
    # halves: west x < centre, east x > centre
    nx = r.nx
    half = nx // 2
    th = np.clip(r.thickness(), 0, None)
    frac = r.frac[1:, :len(F)]
    dep = (th[:, None] * frac).sum(axis=0)          # (nf, nx, ny)
    for lab, sl in (('leeward (west)', slice(0, half)),
                    ('windward (east)', slice(half, nx))):
        v = dep[:, sl].sum(axis=(1, 2)) * a2 / 1e9
        print(f'  {lab}: deposit {v.sum():.4f} km3 (' + ', '.join(
            f'{f.name} {x / v.sum():.2f}' for f, x in zip(F, v)) + ')')
    jy = r.ny // 2
    zf = tops[-1][:, jy]
    dips = np.degrees(np.arctan(np.abs(np.diff(zf)) / r.cellside))
    print(f'  steepest dip along the centre row: west {dips[:half].max():.1f}'
          f' deg, east {dips[half:].max():.1f} deg (the cone 5.7)')
    hs = max(k for k in range(1, len(sea) - 1)
             if sea[k] >= sea[k - 1] and sea[k] > sea[k + 1])
    wd = sea[hs] - tops[hs]
    xx = (np.arange(nx) + 0.5) * r.cellside / 1000 - nx * r.cellside / 2000
    rim = [int(np.argmin(np.abs(xx - v))) for v in (-1.55, 1.55)]
    print(f'  rims of the volcanic top (x -1.55 and +1.55 km, centre row): '
          f'water at the last highstand ({float(r.time[hs]):g} ka, sea '
          f'{sea[hs]:.1f} m) west {wd[rim[0], jy]:.1f} m, east '
          f'{wd[rim[1], jy]:.1f} m; deposit west '
          f'{th[:, rim[0], jy].sum():.1f} m, east '
          f'{th[:, rim[1], jy].sum():.1f} m; at most '
          f'{wd.min():.1f} m of water over the top at that highstand')
    print(f'  end ({float(r.time[-1]):g} ka): sea {sea[-1]:.1f} m, a fall '
          f'of {sea[hs] - sea[-1]:.1f} m from that highstand')
    # figure
    fig, ax = plt.subplots(1, 2, figsize=(15, 5),
                           gridspec_kw={'width_ratios': [2.2, 1]})
    cols = ['#d95f02', '#1b9e77', '#7570b3']
    nb = max(1, (len(r.time) - 1) // 40)
    for k in range(0, len(r.time) - 1, nb):
        sl = slice(k, k + nb)
        t_ = th[sl, :, jy].sum(axis=0)
        f_ = (th[sl, None, :, jy] * frac[sl, :, :, jy]).sum(axis=0)
        dom = np.argmax(f_, axis=0)
        bot = tops[-1][:, jy] - th[k:, :, jy].sum(axis=0)
        for i in range(len(F)):
            s_ = (dom == i) & (t_ > 0)
            ax[0].bar(xx[s_], t_[s_], bottom=bot[s_],
                      width=r.cellside / 1000, color=cols[i % 3],
                      linewidth=0)
    ax[0].plot(xx, tops[0][:, jy], 'k', lw=0.8)
    ax[0].plot(xx, tops[-1][:, jy], 'k', lw=0.8)
    ax[0].axhline(float(sea[hs]), color='b', lw=0.6, ls='--')
    from matplotlib.patches import Patch
    ax[0].legend(handles=[Patch(color=cols[i % 3], label=f.name)
                          for i, f in enumerate(F)], fontsize=8,
                 loc='lower center')
    ax[0].set_xlim(-3, 3)
    ax[0].set_ylim(-150, 55)
    ax[0].set_xlabel('x from the centre (km; wind from the east, right)')
    ax[0].set_ylabel('elevation (m)')
    ax[0].set_title(f'section through the centre (dominant sediment, '
                    f'packages of {nb:g} ka; dashed: last highstand)')
    im = ax[1].pcolormesh(xx, xx, np.clip(wd, 0, 120).T, shading='auto',
                          cmap='Blues')
    fig.colorbar(im, ax=ax[1], label='water depth (m)')
    ax[1].set_aspect('equal')
    ax[1].set_xlim(-3.5, 3.5)
    ax[1].set_ylim(-3.5, 3.5)
    ax[1].set_title(f'water depth at {float(r.time[hs]):g} ka')
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def statistics_report(r, name, folder, path):
    """Keep-up factory statistics (96), Model Run 1 of Burgess (2013): the
    facies statistics of the log against Table 3, the factories' share of
    the grid through time (Fig. 5) and the water depth at the end;
    stats.png (nodes held by each factory, the facies laid at x = 25
    through time, unit thicknesses at the centre against the exponential
    of the same mean)"""
    import re
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from sedarch.carbonatePlatform import statistics as st
    cfg = _run_config(name)
    F = cfg.platform.factories
    m = _maps_of(folder, ['CARB_OCCUPANT', 'CARB_FACIES'])
    occ = np.array(m['CARB_OCCUPANT'])          # (steps + 1, nx, ny)
    fac = np.array(m['CARB_FACIES'])[1:]        # (steps, nx, ny)
    log = open(os.path.join(folder, 'run.log')).read()
    i = log.find('facies statistics (a step')
    for line in log[i:].splitlines()[1:]:
        if not line.startswith('    '):
            break
        print('  log:' + line[3:])
    sea = np.asarray(r.sea, np.float64)
    tops = np.array([a.astype(np.float64) for a in r.abs_top])
    wd = sea[-1] - tops[-1]
    print(f'  water at the end {wd.min():.2f} to {wd.max():.2f} m (mean '
          f'{wd.mean():.2f}): keep-up')
    half = occ[len(occ) // 2:]
    cnt = [(half == k + 1).sum(axis=(1, 2)) for k in range(len(F))]
    print('  nodes held in the second half (mean, of '
          f'{r.nx * r.ny}): ' + ', '.join(
              f'{f.name} {c.mean():.0f}' for f, c in zip(F, cnt)) +
          f', empty {(half == 0).sum(axis=(1, 2)).mean():.0f}; Burgess '
          '(2013, Fig. 5): about 500 each')
    ix, iy = r.nx // 2, r.ny // 2
    th = np.diff(tops[:, ix, iy])
    u = st.units(fac[:, ix, iy].astype(int), th)
    n, mean, d, p = st.ks_exponential(u)
    # figure
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
    cols = ['#d95f02', '#1b9e77', '#7570b3']
    tt = np.asarray(r.time, np.float64)
    for k, f in enumerate(F):
        ax[0].plot(tt, (occ == k + 1).sum(axis=(1, 2)), color=cols[k],
                   lw=0.8, label=f.name)
    ax[0].set_xlabel('time (ka)')
    ax[0].set_ylabel('nodes held')
    ax[0].legend(fontsize=8)
    ax[0].set_title('factories on the grid (Fig. 5 of Burgess 2013)')
    sec = fac[:, :, 25]
    from matplotlib.colors import ListedColormap
    # carried facies (downslope_transport) in pale colours of their
    # factory
    pale = {'#d95f02': '#fdb98a', '#1b9e77': '#9ee0c8', '#7570b3': '#c9c6ea'}
    moving = [k for k, f in enumerate(F) if cfg.platform.downslope_transport
              and f.cellular and f.transport_fraction > 0]
    ncls = len(F) + len(moving)
    cm = ListedColormap(['white'] + cols[:len(F)] +
                        [pale[cols[k]] for k in moving])
    ax[1].pcolormesh((np.arange(r.nx + 1)) * r.cellside / 1000,
                     tt, sec, cmap=cm, vmin=-0.5, vmax=ncls + 0.5,
                     shading='flat')
    ax[1].set_xlabel('x (km)')
    ax[1].set_ylabel('time (ka)')
    ax[1].set_title('facies laid along y = 25 (white: none' +
                    (', pale: carried' if moving else '') + ')')
    if moving:
        carried = (fac > len(F)).mean()
        print(f'  carried facies: {carried:.3f} of the map over the steps, '
              f'{(fac[-1] > len(F)).mean():.3f} in the last step; '
              f'Burgess (2013, Model Run 3): 10 % of the planform area')
    if n > 1:
        x = np.sort(u)
        ax[2].step(x, np.arange(1, n + 1) / n, where='post', color='k',
                   label=f'{n} units')
        g = np.linspace(0, x.max(), 200)
        ax[2].plot(g, 1 - np.exp(-g / mean), 'r', label='exponential')
        ax[2].legend(fontsize=8)
        ax[2].set_title(f'units at ({ix}, {iy}): D {d:.2f}, p {p:.3f}')
    ax[2].set_xlabel('unit thickness (m)')
    ax[2].set_ylabel('cumulative share')
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def islands_report(r, name, folder, path):
    """Islands built by onshore transport (98), after Xi and Burgess
    (2022): the statistics of the log, the share of the platform top laid
    in each water-depth class, the islands at the end; islands.png (water
    depth at the end, the facies and the water-depth class of what was
    laid along the dip section x = 15 through time)"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    cfg = _run_config(name)
    F = cfg.platform.factories
    m = _maps_of(folder, ['CARB_FACIES', 'CARB_CARRIED'])
    fac = np.array(m['CARB_FACIES'])[1:]
    log = open(os.path.join(folder, 'run.log')).read()
    for key in ('onshore transport: carried', 'facies statistics (a step'):
        i = log.find(key)
        if i >= 0:
            j = log.rfind('\n', 0, i) + 1
            for line in log[j:].splitlines()[:12]:
                if line.strip() and (line.startswith('    ') or
                                     key in line):
                    print('  log:' + line[1:])
                elif line.strip() and not line.startswith('    '):
                    if key not in line:
                        break
    sea = np.asarray(r.sea, np.float64)
    tops = np.array([a.astype(np.float64) for a in r.abs_top])
    wd = sea[-1] - tops[-1]
    th = np.diff(tops, axis=0)
    # water depth at which each step's deposit was laid (end of step)
    wl = sea[1:, None, None] - tops[1:]
    lay = th > 0.001
    cls = np.where(~lay, 0, np.where(wl < 0, 3, np.where(wl < 1, 2, 1)))
    half = slice(len(cls) // 2, None)
    tot = lay[half].sum()
    print('  laid in the second half: ' + ', '.join(
        f'{n} {100 * (cls[half] == k).sum() / max(tot, 1):.0f} %'
        for k, n in ((1, 'subtidal (> 1 m)'), (2, 'intertidal (0-1 m)'),
                     (3, 'supratidal'))))
    print(f'  water at the end {wd.min():.2f} to {wd.max():.2f} m; land '
          f'{100 * (wd < 0).mean():.0f} %, intertidal '
          f'{100 * ((wd >= 0) & (wd < 1)).mean():.0f} % of the grid')
    tt = np.asarray(r.time, np.float64)
    ix = r.nx // 2
    fig, ax = plt.subplots(1, 3, figsize=(16, 5))
    yk = np.arange(r.ny + 1) * r.cellside / 1000
    xk = np.arange(r.nx + 1) * r.cellside / 1000
    pc = ax[0].pcolormesh(xk, yk, wd.T, cmap='RdYlBu', vmin=-1, vmax=3,
                          shading='flat')
    fig.colorbar(pc, ax=ax[0], label='water depth (m)')
    ax[0].set_aspect('equal')
    ax[0].set_xlabel('x (km)')
    ax[0].set_ylabel('y (km), landward up')
    ax[0].set_title('water depth at the end')
    cols = ['#d95f02', '#1b9e77', '#7570b3']
    cm = ListedColormap(['white'] + cols[:len(F)])
    ax[1].pcolormesh(yk, tt, fac[:, ix, :], cmap=cm, vmin=-0.5,
                     vmax=len(F) + 0.5, shading='flat')
    ax[1].set_xlabel('y (km)')
    ax[1].set_ylabel('time (ka)')
    ax[1].set_title(f'facies laid along x = {ix} (white: none)')
    cm2 = ListedColormap(['white', '#2c7fb8', '#fdae61', '#d7191c'])
    ax[2].pcolormesh(yk, tt, cls[:, ix, :], cmap=cm2, vmin=-0.5, vmax=3.5,
                     shading='flat')
    ax[2].set_xlabel('y (km)')
    ax[2].set_title('laid subtidal (blue), intertidal (orange), '
                    'supratidal (red)')
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def luconia_report(r, name, folder, path):
    """Central Luconia platform (97), the validation case of CarboKitten:
    the four criteria of Hidding et al. (2026, Sect. 4) and the
    observations of Henglai et al. (2024) on the main run (after the 500 ka
    pre-run): thickness at the centre, the area of the platform top (water
    < 20 m) at each Myr (backstepping to a pinnacle), the exposures of the
    top (zone boundaries), when the top drowns, the flank and the sediment
    of top and slope; luconia.png (section through the centre with
    dominant sediment and 1 Myr time lines; sea level against age)"""
    import re
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    cfg = _run_config(name)
    F = cfg.platform.factories
    sea = np.asarray(r.sea, np.float64)
    tt = np.asarray(r.time, np.float64)
    tops = np.array([a.astype(np.float64) for a in r.abs_top])
    k0 = int(np.argmin(np.abs(tt - 500)))
    age = 15.48 - (tt - 500) / 1000
    a2 = r.cellside ** 2
    log = open(os.path.join(folder, 'run.log')).read()
    mm = re.search(r'taken back ([0-9.eE+-]+) km3, settled ([0-9.eE+-]+) '
                   r'km3, loose at the end ([0-9.eE+-]+) km3', log)
    prod = sum(float(x) for x in re.findall(
        r'carbonate platform, \w+: ([0-9.eE+-]+) km3', log))
    tb, st, lo = (float(x) for x in mm.groups())
    print(f'  active layer: made {prod:.4f} + taken back {tb:.4f} = '
          f'{prod + tb:.4f} km3; settled {st:.4f} + loose {lo:.5f} = '
          f'{st + lo:.4f} km3')
    ix, iy = r.nx // 2, r.ny // 2
    dep = tops[-1] - tops[k0]
    print(f'  main run (15.48 to 11.48 Ma): {dep[ix, iy]:.0f} m laid at '
          f'the centre, at most {dep.max():.0f} m (Henglai: about 650 m '
          f'in well D; CarboKitten about 550 m); pre-run '
          f'{tops[k0, ix, iy] - tops[0, ix, iy]:.0f} m')
    wd = sea[:, None, None] - tops
    print('  platform top (water < 20 m), km2: ' + ', '.join(
        f'{age[k]:.2f} Ma {(((wd[k] < 20) & (wd[k] > -50)).sum() * a2 / 1e6):.1f}'
        for k in range(k0, len(tt), 1000)) + ' (Henglai: about 30 km2, '
        'backstepping to a pinnacle)')
    # exposures of the centre in the main run
    dry = wd[k0:, ix, iy] <= 0.001
    starts = [k0 + k for k in range(1, len(dry)) if dry[k] and not dry[k - 1]]
    print(f'  exposures of the centre in the main run: {len(starts)} ('
          + ', '.join(f'{age[k]:.2f}' for k in starts[:12])
          + (' ...' if len(starts) > 12 else '') + ' Ma)')
    share = [(wd[k] <= 0.001).sum() / max(1, (wd[k] < 20).sum())
             for k in range(len(tt))]
    big = [k for k in range(k0 + 1, len(tt))
           if share[k] > 0.5 and share[k - 1] <= 0.5]
    print(f'  falls that expose most of the top: {len(big)} ('
          + ', '.join(f'{age[k]:.2f}' for k in big) + ' Ma; Henglai: five '
          'zones bounded by low-porosity, partly exposed intervals)')
    shallow = np.where(wd[k0:, ix, iy] < 20)[0]
    last = age[k0 + shallow[-1]] if len(shallow) else float('nan')
    print(f'  centre last within 20 m of sea level at {last:.2f} Ma; water '
          f'at the end {wd[-1, ix, iy]:.0f} m (Henglai: drowned about '
          '12 Ma)')
    zf = tops[-1][:, iy]
    dips = np.degrees(np.arctan(np.abs(np.diff(zf)) / r.cellside))
    th = np.clip(np.diff(tops[k0:], axis=0), 0, None)
    frac = r.frac[k0 + 1:, :len(F)]
    comp = (th[:, None] * frac).sum(axis=0)       # (nf, nx, ny)
    top0 = wd[k0] < 20
    slope = (~top0) & (dep > 1)
    for lab, msk in (('pre-run top', top0), ('slope and basin', slope)):
        v = comp[:, msk].sum(axis=1)
        print(f'  {lab}: ' + ', '.join(f'{f.name} {x / v.sum():.2f}'
                                        for f, x in zip(F, v)))
    print(f'  steepest dip along the centre row at the end {dips.max():.1f}'
          f' deg')
    # figure
    fig, ax = plt.subplots(1, 2, figsize=(15, 5.2),
                           gridspec_kw={'width_ratios': [2.4, 1]})
    cols = ['#2c7fb8', '#e6ab02', '#66a61e']
    xx = (np.arange(r.nx) + 0.5) * r.cellside / 1000
    nb = 20
    for k in range(k0, len(tt) - 1, nb):
        a, b = k - k0, min(k - k0 + nb, len(th))
        t_ = th[a:b, :, iy].sum(axis=0)
        f_ = (th[a:b, None, :, iy] * frac[a:b, :, :, iy]).sum(axis=0)
        dom = np.argmax(f_, axis=0)
        bot = tops[k][:, iy]
        for i in range(len(F)):
            s_ = (dom == i) & (t_ > 0.05)
            ax[0].bar(xx[s_], t_[s_], bottom=bot[s_],
                      width=r.cellside / 1000, color=cols[i % 3],
                      linewidth=0)
    for j in range(0, 5):
        k = min(k0 + 1000 * j, len(tt) - 1)
        ax[0].plot(xx, tops[k][:, iy], 'k', lw=0.9 if j else 1.4)
    ax[0].plot(xx, tops[-1][:, iy], 'k', lw=1.4)
    from matplotlib.patches import Patch
    ax[0].legend(handles=[Patch(color=cols[i % 3], label=f.name)
                          for i, f in enumerate(F)], fontsize=8,
                 loc='upper left')
    ax[0].set_xlabel('x (km)')
    ax[0].set_ylabel('elevation in the subsiding frame (m)')
    ax[0].set_title('main run through the centre: dominant sediment in '
                    '20 ka packages, lines every 1 Myr (15.48 to 11.48 Ma)')
    ax[1].plot(age[k0:], sea[k0:] - 5 - 0.15 * (tt[k0:] - 500), 'b',
               lw=0.8)
    ax[1].invert_xaxis()
    ax[1].set_xlabel('age (Ma)')
    ax[1].set_ylabel('eustatic sea level (m)')
    ax[1].set_title('Morley et al. (2021), as Henglai et al. (2024)')
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def luconia_measured_report(r, name, folder, path):
    """Central Luconia platform from measured inputs (108) and its variants
    (haq_eustasy, no_eustasy, deep_production) against the data: Henglai
    et al. (2024: at least 650 m of carbonate in well D from 15.5 to 12 Ma,
    a platform of about 30 km2 backstepping to a pinnacle, exposure at the
    top of Zone 2, platform tops laid within 20 m of sea level, drowned
    about 12 Ma in its last 70-80 m) and Zampetti et al. (2004: relief
    about 450 m, flanks of 12-17 degrees, slide scars of 27-28), and
    luconia_measured.png"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    runs = [('Morley (base)', r)]
    for v, lab in (('haq_eustasy', 'Haq eustasy'),
                   ('no_eustasy', 'no eustasy'),
                   ('deep_production', 'production scale 15 m')):
        res = os.path.join(folder, v, 'result.gridb')
        if os.path.exists(res):
            runs.append((lab, Result(res)))
    a2 = r.cellside ** 2
    ix, iy = r.nx // 2, r.ny // 2
    marks = (15.0, 14.0, 13.0, 12.5, 12.0)
    print('  run                    centre m (max) | top km2 (water < 20 m) '
          'at ' + '/'.join(f'{m:g}' for m in marks) + ' Ma | centre '
          'exposed (times) | centre last < 20 m, water at 12 Ma | relief m '
          '| flank deg (median of 2-45, max)')
    rows = []
    for lab, rr in runs:
        tt = np.asarray(rr.time, np.float64)
        age = 15.5 - tt / 1000.0
        sea = np.asarray(rr.sea, np.float64)
        tops = np.array([a.astype(np.float64) for a in rr.abs_top])
        wd = sea[:, None, None] - tops
        dep = np.asarray(rr.surf[-1], np.float64) - rr.surf[0]  # laid
        area = []
        for m in marks:
            k = int(np.argmin(abs(age - m)))
            area.append(((wd[k] < 20) & (wd[k] > -50)).sum() * a2 / 1e6)
        dry = wd[:, ix, iy] <= 0.001
        nexp = int(sum(1 for k in range(1, len(dry))
                       if dry[k] and not dry[k - 1]))
        sh = np.where(wd[:, ix, iy] < 20)[0]
        last = age[sh[-1]] if len(sh) else float('nan')
        edge = np.concatenate([tops[-1][0], tops[-1][-1],
                               tops[-1][:, 0], tops[-1][:, -1]])
        relief = tops[-1].max() - np.median(edge)
        gx, gy = np.gradient(tops[-1], rr.cellside)
        dip = np.degrees(np.arctan(np.hypot(gx, gy)))
        fl = dip[(dip > 2) & (dip < 45)]
        med = float(np.median(fl)) if fl.size else 0.0
        rows.append((lab, tops, wd, age, sea))
        print(f'  {lab:22s} {dep[ix, iy]:4.0f} ({dep.max():.0f}) | '
              + '/'.join(f'{x:.1f}' for x in area)
              + f' | {nexp} | {last:.2f} Ma, {wd[-1, ix, iy]:.0f} m | '
              f'{relief:.0f} | {med:.1f}, {dip.max():.1f}')
    print('  data: Henglai et al. (2024) at least 650 m in well D, about '
          '30 km2 backstepping to a pinnacle, exposed at the top of Zone 2, '
          'drowned about 12 Ma; Zampetti et al. (2004) relief about 450 m, '
          'flanks 12-17 deg, scars 27-28 deg; porosity is not modelled')
    fig, ax = plt.subplots(1, 3, figsize=(17, 4.8),
                           gridspec_kw={'width_ratios': [1.6, 1, 1]})
    xx = (np.arange(r.nx) + 0.5) * r.cellside / 1000
    for lab, tops, wd, age, sea in rows:
        ax[0].plot(xx, tops[-1][:, iy] - tops[-1][:, iy].min(), label=lab)
        ar = [((wd[k] < 20) & (wd[k] > -50)).sum() * a2 / 1e6
              for k in range(len(age))]
        ax[1].plot(age, ar, label=lab)
        ax[2].plot(age, sea, label=lab)
    ax[0].set_title('top of the deposit at 12 Ma through the centre '
                    '(above its lowest point)', fontsize=9)
    ax[0].set_xlabel('x (km)')
    ax[0].set_ylabel('m')
    ax[1].axhline(30, color='k', ls=':', lw=0.8)
    ax[1].set_title('platform top (water < 20 m), km2; dotted: Henglai '
                    'about 30', fontsize=9)
    ax[2].set_title('sea level relative to 15.5 Ma (m)', fontsize=9)
    for a in ax[1:]:
        a.invert_xaxis()
        a.set_xlabel('age (Ma)')
    for a in ax:
        a.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def _luconia_score(rr):
    """Measures of a Central Luconia run at the centre (well D) for
    luconia_fitted_report: dict of values, and passes on the platform of
    Henglai et al. (2024) (fit: eight measures; held: one held out) and
    on another platform of the province, that of Zampetti et al. (2003,
    2004) (other: three measures, reported, not scored)"""
    from scipy import ndimage
    t = np.asarray(rr.time, np.float64)
    age = 15.5 - t / 1000.0
    sea = np.asarray(rr.sea, np.float64)
    tops = np.array([a.astype(np.float64) for a in rr.abs_top])
    TH = np.diff(np.asarray(rr.surf, np.float64), axis=0)
    FR = np.asarray(rr.frac[1:], np.float64)
    plat, clay = FR[:, 0], FR[:, 3]
    nl, nx, ny = TH.shape
    ix, iy = nx // 2, ny // 2
    cs = float(rr.cellside)
    a2 = cs * cs / 1e6
    th, cl = TH[:, ix, iy], clay[:, ix, iy]
    cb = FR[:, 0, ix, iy] + FR[:, 2, ix, iy]
    ok = np.where((cb >= 0.1) & (th > 0.01))[0]
    top = ok[-1] if len(ok) else 0       # last layer with carbonate
    j = top                              # argillaceous top: 30 m windows
    while j >= 0:                        # down from the top, 10 % clay
        acc = c = 0.0
        i = j
        while i >= 0 and acc < 30:
            acc += th[i]
            c += th[i] * cl[i]
            i -= 1
        if acc > 0 and c / acc < 0.1:
            break
        j -= 1
    arg = th[j + 1:top + 1].sum()
    gross = th[:top + 1].sum()
    below = th[:j + 1].sum()
    clean = ((th[:j + 1] * cl[:j + 1]).sum() / below if below >= 100
             else 1.0)
    dry = (sea - tops[:, ix, iy]) <= 0.001
    kd = top + 1                         # node of the drowned top
    ev = [k for k in range(1, kd + 1) if dry[k] and not dry[k - 1]]
    carb = TH * plat
    area = (carb.sum(axis=0) > 100).sum() * a2
    th3 = [(carb[i * nl // 3:(i + 1) * nl // 3].sum(axis=0) > 10).sum() * a2
           for i in range(3)]
    water = sea[-1] - tops[-1][ix, iy]

    def floor(k):
        z = tops[k]
        return np.concatenate([z[0], z[-1], z[:, 0], z[:, -1]]).mean()
    z = tops[kd]
    fl = floor(kd)
    rl = z[ix, iy] - fl
    dips = []
    for ang in np.arange(8) * np.pi / 4:  # 10-90 % of the relief, 8 ways
        rr_ = np.arange(0, min(nx, ny) // 2 - 1, 0.25)
        prof = ndimage.map_coordinates(
            z, [ix + rr_ * np.cos(ang), iy + rr_ * np.sin(ang)], order=1)
        try:
            d1 = rr_[np.where(prof <= z[ix, iy] - 0.1 * rl)[0][0]]
            d2 = rr_[np.where(prof <= z[ix, iy] - 0.9 * rl)[0][0]]
            dips.append(np.degrees(np.arctan(0.8 * rl /
                                             max((d2 - d1) * cs, 1e-6))))
        except IndexError:
            pass
    dip = float(np.mean(dips)) if dips and rl > 20 else float('nan')
    lab, _ = ndimage.label(z > fl + 20)
    body = lab == lab[ix, iy] if rl > 20 else np.zeros_like(z, bool)
    out = (~body) & (carb[:kd].sum(axis=0) >= 1.0)
    shed = (ndimage.distance_transform_edt(~body)[out].max() * cs / 1000
            if out.any() and body.any() else 0.0)
    lastexp = (age[ev[-1]] - age[kd]) * 1000 if ev else float('nan')
    k15 = int(np.argmin(abs(age - 15.0)))
    rel15 = tops[k15][ix, iy] - floor(k15)
    v = dict(gross=gross, top=age[min(kd, nl)], arg=arg,
             cover=th[kd:].sum(), clean=clean, expo=len(ev), area=area,
             dip=dip, lastexp=lastexp, shed=shed, rel15=rel15, water=water)
    fit = dict(gross=gross >= 650,
               top=10.8 <= v['top'] <= 13.2 and kd < nl and water > 30,
               arg=50 <= arg <= 70, cover=v['cover'] > 1, clean=clean <= 0.1,
               expo=len(ev) >= 1, area=20 <= area <= 40,
               retreat=th3[2] < th3[0])
    held = dict(lastexp=50 <= lastexp <= 500)
    other = dict(dip=10 <= dip <= 20, shed=1.0 <= shed <= 2.0,
                 rel15=rel15 <= 100)
    return v, fit, held, other, TH, clay, tops, age


def luconia_fitted_report(r, name, folder, path):
    """Central Luconia platform fitted to its drowning (109), its
    variant without the clay rise and the one with a fault in place of the
    late subsidence pulse, scored at the centre (well D) against
    what the wells and seismic of this platform show (Henglai et al.
    2024): eight measures the onset was fitted on and one held out; three
    measures of another platform of the province (Zampetti et al. 2003,
    2004) reported apart, not scored; luconia_fitted.png (section through the centre coloured
    by clay share, and the column at the well)"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    runs = [('fitted (clay rise 12.34 Ma)', r)]
    for v, lab in (('no_clay_rise', 'no clay rise'),
                   ('fault_for_pulse', 'fault, no pulse (12.69 Ma)')):
        res = os.path.join(folder, v, 'result.gridb')
        if os.path.exists(res):
            runs.append((lab, Result(res)))
    print('  run                          | gross m | top Ma | argill. top m '
          '| cover m | clay below | exposures | area km2 || flank deg | '
          'last exposure ka before top | shed km | relief at 15 Ma m')
    keep = None
    for lab, rr in runs:
        v, fit, held, other, TH, clay, tops, age = _luconia_score(rr)
        keep = keep or (TH, clay, tops, age, v)
        miss = [k for k, p in {**fit, **held}.items() if not p]
        omiss = [k for k, p in other.items() if not p]
        print(f'  {lab:28s} | {v["gross"]:5.0f} | {v["top"]:5.2f} | '
              f'{v["arg"]:4.0f} | {v["cover"]:4.0f} | {v["clean"]:4.0%} | '
              f'{v["expo"]:2d} | {v["area"]:4.1f} || {v["dip"]:4.1f} | '
              f'{v["lastexp"]:4.0f} | {v["shed"]:3.1f} | {v["rel15"]:4.0f}'
              f'  -> {sum(fit.values())}/8 + {sum(held.values())}/1'
              + (f', misses {" ".join(miss)}' if miss else '')
              + f'; other platform {sum(other.values())}/3'
              + (f', off {" ".join(omiss)}' if omiss else ''))
    print('  data, this platform (Henglai et al. 2024): at least 650 m of '
          'carbonate in well D, top 12 Ma under shale, upper Zone 1 of '
          'interbedded shale and carbonate 50-70 m, about 30 km2, exposure '
          'at the top of Zone 2. Limits: gross >= 650 m, top 10.8-13.2 Ma '
          'and drowned (> 30 m of water at the end), argillaceous top '
          '50-70 m, cover > 1 m, clay below <= 10 %, exposures >= 1, area '
          '20-40 km2, retreat; held out: last exposure 50-500 ka before the '
          'top. Another platform of the province (Zampetti et al. 2003, '
          '2004), reported, not scored: flanks 12-17 deg (limits 10-20), '
          'slides about 1.5 km (1-2), relief about 50 m early (<= 100 m at '
          '15 Ma)')
    TH, clay, tops, age, v = keep
    nl, nx, ny = TH.shape
    iy = ny // 2
    xx = (np.arange(nx) + 0.5) * r.cellside / 1000 - nx * r.cellside / 2000
    surf = np.asarray(r.surf, np.float64)[:, :, iy]
    base = np.asarray(r.abs_top[-1], np.float64)[:, iy] - \
        surf[-1] + surf[0]
    fig, ax = plt.subplots(1, 2, figsize=(14, 5.2),
                           gridspec_kw={'width_ratios': [2.2, 1]})
    lo = base[None, :] + surf[:-1] - surf[0]
    hi = base[None, :] + surf[1:] - surf[0]
    cmap = plt.get_cmap('YlOrBr')
    from matplotlib.collections import PolyCollection
    dx = 0.5 * r.cellside / 1000
    quads, share = [], []
    for k in range(nl):                  # one quad per layer and node
        for i in np.where((hi[k] - lo[k]) > 0.01)[0]:
            quads.append([(xx[i] - dx, lo[k, i]), (xx[i] + dx, lo[k, i]),
                          (xx[i] + dx, hi[k, i]), (xx[i] - dx, hi[k, i])])
            share.append(clay[k, i, iy])
    pc = PolyCollection(quads, array=np.array(share), cmap=cmap, lw=0)
    pc.set_clim(0, 1)
    ax[0].add_collection(pc)
    fig.colorbar(pc, ax=ax[0], fraction=0.03, label='clay share')
    every = max(int(round(500.0 / (r.time[1] - r.time[0]))), 1)
    for k in range(0, nl, every):
        ax[0].plot(xx, hi[k], color='k', lw=0.5)
    ax[0].plot(xx, hi[-1], color='k', lw=1)
    ax[0].set_xlabel('distance from the well, W-E (km)')
    ax[0].set_ylabel('m below sea level at the end (subsided)')
    ax[0].set_title('section through the well coloured by clay share; '
                    'lines every 0.5 My', fontsize=9)
    ix = nx // 2
    zc = np.concatenate([[0], np.cumsum(TH[:, ix, iy])])
    ax[1].barh(0.5 * (zc[1:] + zc[:-1]), clay[:, ix, iy],
               height=np.diff(zc), color='#8c5a2b')
    ax[1].axhspan(v['gross'] - v['arg'], v['gross'], color='orange',
                  alpha=0.25, label=f'argillaceous top {v["arg"]:.0f} m')
    ax[1].set_xlabel('clay share at the well')
    ax[1].set_ylabel('m above the base')
    ax[1].set_xlim(0, 1)
    ax[1].legend(fontsize=8)
    ax[1].set_title(f'well D column: {v["gross"]:.0f} m, top '
                    f'{v["top"]:.2f} Ma', fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def _read_segy(path):
    """(sample interval ms, trace x, data (samples, traces)) of a SEG-Y
    file of IEEE floats as sedarch writes them"""
    raw = open(path, 'rb').read()
    dt = struct.unpack_from('>h', raw, 3216)[0] / 1000.0
    ns = struct.unpack_from('>h', raw, 3220)[0]
    size = 240 + 4 * ns
    n = (len(raw) - 3600) // size
    xs, data = [], np.zeros((ns, n), np.float32)
    for j in range(n):
        at = 3600 + j * size
        sc = struct.unpack_from('>h', raw, at + 70)[0]
        x = struct.unpack_from('>i', raw, at + 72)[0]
        xs.append(x / -sc if sc < 0 else x * max(sc, 1))
        data[:, j] = np.frombuffer(raw, '>f4', ns, at + 240)
    return dt, np.array(xs), data


# Base case of CarboSeis v0.1 (Li and AlKawai 2026, reproduction package,
# tables/base_case.csv): interior, margin, slope, basin floor
CARBOSEIS_BASE = {
    'laid thickness, median (m)': (550.3, 540.8, 278.1, 160.6),
    'compacted thickness, median (m)': (402.2, 388.1, 131.4, 62.93),
    'water depth of deposition, median (m)': (0.1378, 0.201, 4.377, 326.4),
    'share laid above the fair-weather wave base': (1, 0.9467, 0.5517, 0),
    'share exposed over 20 ka': (0.2674, 0.2506, 0.1438, 0),
    'porosity after diagenesis, mean': (0.2106, 0.2042, 0.1742, 0.1043),
    'porosity before diagenesis, mean': (0.2732, 0.2674, 0.2364, 0.1583),
    'Vp, mean (m/s)': (4356, 4375, 4411, 4386),
    'density, mean (g/cm3)': (2.36, 2.371, 2.418, 2.52),
    'top reflection coefficient, median': (0.2442, 0.2522, 0.2389, 0.2382),
    'top reflection positive, share of traces': (1, 1, 1, 1),
    'top amplitude level 1, median': (0.2481, 0.2495, 0.2365, 0.2358),
    'top amplitude level 2 / level 1, median': (1.002, 0.983, 0.9733,
                                                0.9462),
    'dip of the carbonate top, 90th percentile (deg)': (5.226, 22.62, 24.01,
                                                        2.318),
    'texture: boundstone': (0.361, 0.3056, 0.2048, 0.0),
    'texture: grainstone': (0.3936, 0.3947, 0.2366, 0.0),
    'texture: packstone': (0.2026, 0.2435, 0.2118, 0.002298),
    'texture: wackestone': (0.02062, 0.03126, 0.1301, 0.1025),
    'texture: mudstone': (0.01464, 0.01721, 0.122, 0.3979),
    'texture: argillaceous': (0.007544, 0.007719, 0.0947, 0.4973),
}


def platform_seismic_report(r, name, folder, path):
    """Luconia platform to seismic (99): the measures by zone of the log
    (carbonate_zones.csv) against the base case of CarboSeis (Li and
    AlKawai 2026); seismic.png (impedance and texture in depth, the level-1
    and level-2 sections in time)"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    rows = {}
    for line in open(os.path.join(folder, 'carbonate_zones.csv')):
        k, *v = line.rstrip('\n').split(',')
        if k != 'measure':
            rows[k.replace(';', ',')] = [float(a) if a else math.nan
                                        for a in v]
    print(f'  {"measure (here / CarboSeis base case)":<48}'
          f'{"interior":>18}{"margin":>18}{"slope":>18}{"basin":>18}')
    for k, v in rows.items():
        ref = CARBOSEIS_BASE.get(k)
        cells = ''.join(
            f'{(f"{a:.4g}" if math.isfinite(a) else "-") + (" / " + f"{b:.4g}" if ref else ""):>18}'
            for a, b in zip(v, ref or v))
        print(f'  {k:<48}{cells}')
    dz, x, imp = _read_segy(os.path.join(folder, 'carbonate_impedance.sgy'))
    _, _, tex = _read_segy(os.path.join(folder, 'carbonate_texture.sgy'))
    dt1, _, l1 = _read_segy(os.path.join(folder, 'carbonate_level1.sgy'))
    dt2, _, l2 = _read_segy(os.path.join(folder, 'carbonate_level2.sgy'))
    inside = np.where((tex > 0).any(axis=1))[0]
    z0 = max(0, inside[0] - 150) if len(inside) else 0
    z1 = min(imp.shape[0], inside[-1] + 150) if len(inside) else imp.shape[0]
    _, _, vp = _read_segy(os.path.join(folder, 'carbonate_velocity.sgy'))
    twt = np.vstack([np.zeros((1, vp.shape[1])),
                     2 * np.cumsum(dz / vp, axis=0)])   # s at cell tops
    t0 = max(0, int(twt[z0].min() * 1000 / dt1))
    t1 = min(l1.shape[0], int(twt[z1].max() * 1000 / dt1) + 1)
    fig, ax = plt.subplots(2, 2, figsize=(13, 8.5))
    xk = x / 1000.0
    ext = [xk[0], xk[-1], z1 * dz, z0 * dz]
    im = ax[0, 0].imshow(imp[z0:z1] / 1000, aspect='auto', extent=ext,
                         cmap='viridis')
    fig.colorbar(im, ax=ax[0, 0], label='impedance (km/s g/cm3)')
    ax[0, 0].set_title('impedance in depth')
    tc = np.ma.masked_equal(tex[z0:z1], 0)
    from matplotlib.colors import ListedColormap
    cm = ListedColormap(['#1b7837', '#fdb863', '#e08214', '#b2abd2',
                         '#8073ac', '#542788'])
    im = ax[0, 1].imshow(tc, aspect='auto', extent=ext, cmap=cm, vmin=0.5,
                         vmax=6.5, interpolation='nearest')
    cb = fig.colorbar(im, ax=ax[0, 1], ticks=range(1, 7))
    cb.ax.set_yticklabels(['bound', 'grain', 'pack', 'wacke', 'mud',
                           'argil'])
    ax[0, 1].set_title('dominant texture')
    for a_, d, dt_, t in ((ax[1, 0], l1, dt1, 'level 1: convolution'),
                          (ax[1, 1], l2, dt2, 'level 2: point-spread '
                           'image')):
        v = np.abs(l1[t0:t1]).max()
        a_.imshow(d[t0:t1], aspect='auto', cmap='seismic', vmin=-v, vmax=v,
                  extent=[xk[0], xk[-1], t1 * dt_ / 1000, t0 * dt_ / 1000])
        a_.set_title(t + ', 30 Hz Ricker')
        a_.set_ylabel('two-way time (s)')
    for a_ in ax[0]:
        a_.set_ylabel('depth (m)')
    for a_ in ax.ravel():
        a_.set_xlabel('x (km)')
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)
    print(f'  wrote {path}')

def seaway_report(r, name, folder, path):
    """Platform in a seaway current (110) and its variant without the
    current (no_current): the flow round and over the start, where the
    made and the carried sediment lie (upstream x < -5 km, platform
    within 2 km of its centre at x = -3 km, lee x > -1 km), the fine
    grains on the platform top (winnowing), the platform margins up and
    downstream, and seaway.png (flow speed at the start, carried deposit
    of both runs, section through the middle row)"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    runs = [('current', r, folder)]
    res = os.path.join(folder, 'no_current', 'result.gridb')
    if os.path.exists(res):
        runs.append(('no current', Result(res),
                     os.path.join(folder, 'no_current')))
    cs = r.cellside
    xx = (np.arange(r.nx) + 0.5) * cs / 1000 - r.nx * cs / 2000
    yy = (np.arange(r.ny) + 0.5) * cs / 1000 - r.ny * cs / 2000
    X, Y = np.meshgrid(xx, yy, indexing='ij')
    R = np.hypot(X + 3, Y)
    a2 = cs * cs
    sp = _maps_of(folder, ['ENV_FLOW_SPEED'])['ENV_FLOW_SPEED']
    speed0 = sp[1] if len(sp) > 1 else (sp[0] if sp else None)
    if speed0 is not None:
        far = speed0[(np.abs(Y) < 4) & (X < -7.5)].mean()
        top = speed0[R < 1.0]
        side = speed0[(np.abs(X + 3) < 0.3) & (np.abs(Y) > 2) &
                      (np.abs(Y) < 2.6)]
        print(f'  flow of the first step: far field {far:.3f} m/s, over the '
              f'platform top {top.mean():.3f} m/s (mean), beside it '
              f'{side.mean():.3f} m/s, at most {speed0.max():.3f} m/s')
    zones = (('upstream (x < -5 km)', X < -5), ('platform (r < 2 km)', R < 2),
             ('lee (x > -1 km)', X > -1))
    out = {}
    for lab, rr, fo in runs:
        th = np.clip(rr.thickness(), 0, None)
        ns = rr.frac.shape[1]
        dep = (th[:, None] * rr.frac[1:, :ns]).sum(axis=0)
        car = dep[3:].sum(axis=0)
        made = dep.sum(axis=0)
        print(f'  {lab}: laid {made.sum() * a2 / 1e9:.3f} km3, of it carried '
              f'{car.sum() * a2 / 1e9:.3f} km3')
        for zl, sel in zones:
            print(f'    {zl}: {made[sel].sum() * a2 / 1e9:.3f} km3, carried '
                  f'{car[sel].sum() * a2 / 1e9:.3f} km3')
        topz = R < 1.5
        fine = (dep[2] + dep[5])[topz].sum() / max(made[topz].sum(), 1e-9)
        mid = (dep[1] + dep[4])[topz].sum() / max(made[topz].sum(), 1e-9)
        print(f'    platform top (r < 1.5 km): {made[topz].mean():.1f} m, '
              f'0.05 mm grains {100 * fine:.1f} %, 0.1 mm grains '
              f'{100 * mid:.1f} %')
        j = r.ny // 2
        row = made[:, j]
        plat = row > 0.5 * row.max()
        xs = xx[plat]
        print(f'    middle row: platform (over half the thickest '
              f'{row.max():.0f} m) from x = {xs.min():.1f} to '
              f'{xs.max():.1f} km (upstream margin '
              f'{-3 - xs.min():.1f} km, downstream {xs.max() + 3:.1f} km '
              f'from the centre)')
        lee = (X > -1) & (X < 6) & (np.abs(Y) < 3)
        up = (X < -5) & (np.abs(Y) < 3)
        print(f'    carried sediment, mean over 6 x 7 km: lee '
              f'{car[lee].mean():.2f} m, upstream {car[up].mean():.2f} m')
        out[lab] = (dep, car, made)
    fig, ax = plt.subplots(2, 2, figsize=(13, 8))
    ext = [xx[0] - cs / 2000, xx[-1] + cs / 2000, yy[0] - cs / 2000,
           yy[-1] + cs / 2000]
    if speed0 is not None:
        im = ax[0, 0].imshow(speed0.T, origin='lower', extent=ext,
                             cmap='magma')
        fig.colorbar(im, ax=ax[0, 0], label='m/s')
        ax[0, 0].contour(xx, yy, R.T, [2], colors='w', linewidths=0.8)
    ax[0, 0].set_title('depth-averaged flow speed, first step')
    vmax = max(np.percentile(v[1], 99) for v in out.values())
    for k, lab in enumerate(out):
        a_ = ax[0, 1] if k == 0 else ax[1, 1]
        im = a_.imshow(out[lab][1].T, origin='lower', extent=ext,
                       cmap='viridis', vmin=0, vmax=vmax)
        fig.colorbar(im, ax=a_, label='m')
        a_.contour(xx, yy, R.T, [2], colors='w', linewidths=0.8)
        a_.set_title(f'carried sediment ({lab})')
    j = r.ny // 2
    for lab, ls in (('current', '-'), ('no current', '--')):
        if lab in out:
            dep = out[lab][0]
            ax[1, 0].plot(xx, out[lab][2][:, j], 'k' + ls,
                          label=f'all ({lab})')
            ax[1, 0].plot(xx, (dep[2] + dep[5])[:, j], 'C1' + ls,
                          label=f'0.05 mm ({lab})')
            ax[1, 0].plot(xx, out[lab][1][:, j], 'C0' + ls,
                          label=f'carried ({lab})')
    ax[1, 0].set_xlabel('x (km; the current goes to +x)')
    ax[1, 0].set_ylabel('thickness (m)')
    ax[1, 0].set_title('middle row')
    ax[1, 0].legend(fontsize=7)
    for a_ in (ax[0, 0], ax[0, 1], ax[1, 1]):
        a_.set_xlabel('x (km)')
        a_.set_ylabel('y (km)')
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


if __name__ == '__main__':
    main(sys.argv[1:])

