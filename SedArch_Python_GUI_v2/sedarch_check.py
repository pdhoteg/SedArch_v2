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
"""Measures and a summary figure for a SedArch result (.grid or .gridb).

    python sedarch_check.py output/result.gridb
    python sedarch_check.py output/result.gridb --png summary.png --section 5 8

prints deposit volume and area, maximum thickness, net erosion, composition,
shoreline position and slope on the deposit, and (with --png) writes a
summary figure: initial and final surface with the shorelines, deposit
thickness and composition, and a west-east and a south-north section
coloured by composition. The GUI shows the same in its Check tab.
"""

from __future__ import annotations

import argparse
import os
import struct
import sys

import numpy as np

TYPE_NAMES = {2.0: 'gravel', 0.25: 'sand', 0.02: 'mud', 1.0: 'carbonate',
              0.004: 'clay', 0.03: 'ooze'}
TYPE_COLORS = {'gravel': (0.80, 0.45, 0.15), 'sand': (0.98, 0.85, 0.35),
               'mud': (0.45, 0.50, 0.42), 'carbonate': (0.30, 0.65, 0.90),
               'clay': (0.55, 0.30, 0.25), 'ooze': (0.85, 0.90, 0.95)}
OTHER_COLORS = [(0.85, 0.35, 0.35), (0.55, 0.35, 0.75), (0.35, 0.75, 0.55),
                (0.75, 0.55, 0.30), (0.40, 0.40, 0.80), (0.70, 0.70, 0.30)]


# ------------------------------------------------------------- reading

def read_gridb(path):
    """Records of a .gridb result as (keyword, value) in file order"""
    with open(path, 'rb') as f:
        data = f.read()
    if data[:8] != b'SEDGRIDB':
        raise ValueError(f'{path} is not a .gridb file')
    pos, out = 12, []

    def u32():
        nonlocal pos
        v = struct.unpack_from('<I', data, pos)[0]
        pos += 4
        return v

    def floats(n):
        nonlocal pos
        a = np.frombuffer(data, '<f4', n, pos)
        pos += 4 * n
        return a

    while pos < len(data):
        kind = data[pos]
        klen = struct.unpack_from('<H', data, pos + 1)[0]
        key = data[pos + 3:pos + 3 + klen].decode()
        pos += 3 + klen
        if kind == 0:
            out.append(('', None))
        elif kind == 1:
            out.append((key, float(floats(1)[0])))
        elif kind == 2:
            out.append((key, floats(u32()).copy()))
        elif kind == 3:
            nx, ny = u32(), u32()
            out.append((key, floats(nx * ny).reshape(ny, nx).T.copy()))
        elif kind == 4:
            pos += 1                                    # as-column flag
            nx, ny, nz = u32(), u32(), u32()
            out.append((key, floats(nx * ny * nz).reshape(nz, ny, nx)
                        .transpose(0, 2, 1).copy()))   # (nz, nx, ny)
        elif kind in (7, 10):
            n = u32()
            out.append((key, data[pos:pos + n].decode()))
            pos += n
        else:
            raise ValueError(f'{path}: record kind {kind} not expected')
    return out


def read_grid_text(path):
    """Records of a .grid (text) result as (keyword, value) in file order"""
    with open(path, encoding='utf-8', errors='replace') as f:
        lines = f.read().splitlines()
    out, i, n = [], 0, len(lines)
    while i < n:
        line = lines[i].split('!')[0].strip()
        i += 1
        if '=' not in line:
            continue
        key, val = (t.strip() for t in line.split('=', 1))
        if val:
            try:
                nums = [float(t) for t in val.split()]
                out.append((key, nums[0] if len(nums) == 1
                            else np.array(nums)))
            except ValueError:
                out.append((key, val.strip('"')))
            continue
        # A grid, or a volume: grids separated by blank lines
        blocks, rows = [], []
        while i < n:
            t = lines[i].split('!')[0].strip()
            if '=' in t:
                break
            if not t:
                if rows:
                    blocks.append(rows)
                    rows = []
                i += 1
                continue
            rows.append([float(x) for x in t.split()])
            i += 1
        if rows:
            blocks.append(rows)
        if len(blocks) == 1:
            out.append((key, np.array(blocks[0], dtype=np.float32).T))
        elif blocks:
            out.append((key, np.array([np.array(b, dtype=np.float32).T
                                       for b in blocks])))
    return out


def read_records(path):
    if path.lower().endswith('.gridb'):
        return read_gridb(path)
    return read_grid_text(path)


class Result:
    def __init__(self, path):
        recs = read_records(path)
        self.path = path
        self.title = ''
        self.diam = []
        self.cellside = 100.0
        steps, cur = [], None
        self.shift = None
        self.dx = self.dy = None
        self.bs_thick = self.bs_subs = None
        self.cement = None
        self.ntg = self.net = self.connected = self.body = None
        for k, v in recs:
            if k == 'TITLE' and isinstance(v, str):
                self.title = v.strip().strip('"')
            elif k == 'SED_DIAMETERS':
                self.diam = [float(d) for d in np.atleast_1d(v)]
            elif k == 'CELLSIDE':
                self.cellside = float(np.atleast_1d(v)[0])
            elif k == 'TIME':
                cur = {'time': v, 'sed': []}
                steps.append(cur)
            elif cur is None:
                continue
            elif k == 'SEALEVEL':
                cur['sea'] = v
            elif k == 'BATHYMETRY' or k.startswith('SURFACE_'):
                cur['top'] = v
            elif k.startswith('SED') and k[3:].isdigit():
                cur['sed'].append(v)
            elif k.startswith('PROV_'):
                cur.setdefault('prov', {})[k[5:].lower()] = v
            elif k == 'FACIES':
                cur['facies'] = v
            elif k == 'NET_TO_GROSS':
                self.ntg = v
            elif k == 'NET_THICKNESS':
                self.net = v
            elif k == 'CONNECTED_FRACTION':
                self.connected = v
            elif k == 'NET_BODY':
                self.body = v                      # (n-1, nx, ny)
            elif k == 'TECTONICS':
                cur['tect'] = v
            elif k == 'FAULT_THROW':
                cur['throw'] = v
            elif k == 'FLEX_DEFLECTION':
                cur['flex'] = v
            elif k == 'THERMAL_SUBS':
                cur['thermal'] = v
            elif k == 'TOC_MAP':
                cur['toc'] = v
            elif k == 'BEDROCK_UNIT_MAP':
                cur['unit'] = v
            elif k == 'HORIZON_SHIFT':
                self.shift = v                     # (n, nx, ny)
            elif k == 'HORIZON_DX':
                self.dx = v                        # (n, nx, ny), m
            elif k == 'HORIZON_DY':
                self.dy = v
            elif k == 'BACKSTRIP_THICKNESS':
                self.bs_thick = v                  # (n-1, nx, ny), m
            elif k == 'BACKSTRIP_SUBSIDENCE':
                self.bs_subs = v                   # (n-1, nx, ny), m
            elif k == 'CEMENT_FRACTION':
                self.cement = v                    # (n-1, nx, ny), 0-1
        steps = [s for s in steps if 'top' in s]
        if not steps:
            raise ValueError(f'{path}: no surfaces in the file')
        self.steps = steps
        self.names = [TYPE_NAMES.get(round(d, 3), f'{d:g} mm')
                      for d in self.diam]
        nx, ny = steps[0]['top'].shape
        self.nx, self.ny = nx, ny
        nsed = len(self.diam) or max(len(s['sed']) for s in steps)
        if not self.names:
            self.names = [f'sediment {i + 1}' for i in range(nsed)]
        zero = np.zeros((nx, ny))
        # TECTONICS is the uplift summed since the start. Surfaces are
        # written without it (the uplift is added after writing), so all
        # surfaces share one frame; the surface at the end of step k sat at
        # top + cum[k], and today it sits at top + cum[-1].
        cum = [s.get('tect', zero) for s in steps]
        n = len(steps)
        self.abs_top = [steps[k]['top'] + cum[k] for k in range(n)]
        surf = [None] * n
        # Lowering of each surface by the compaction after it was written
        # (with lateral motion of faults: the surface written less the
        # horizon moved to the node since)
        shift = self.shift if self.shift is not None and \
            self.shift.ndim == 3 and len(self.shift) == n else \
            np.zeros((n, nx, ny))
        self.shift = shift
        for k in range(n):
            # Surfaces moved to their final position ...
            surf[k] = steps[k]['top'] + cum[-1] - shift[k]
        # ... and cut by later erosion
        for k in range(n - 2, -1, -1):
            surf[k] = np.minimum(surf[k], surf[k + 1])
        self.surf = np.array(surf)                 # (n, nx, ny)
        self.cum = cum
        frac, last = [], np.full((nsed, nx, ny), 1.0 / max(nsed, 1))
        for s in steps:
            if len(s['sed']) == nsed:
                last = np.array(s['sed'])
            frac.append(last)
        self.frac = np.array(frac)                 # (n, nsed, nx, ny)
        # Lateral motion: layer k at a node was written at the node it
        # came from
        self.lateral = self.dx is not None and self.dy is not None and \
            self.dx.ndim == 3 and self.dy.ndim == 3 and \
            len(self.dx) == n and len(self.dy) == n
        if self.lateral:
            ix, iy = np.meshgrid(np.arange(nx), np.arange(ny), indexing='ij')
            for k in range(n):
                sx = np.clip(ix - np.floor(self.dx[k] / self.cellside + 0.5)
                             .astype(int), 0, nx - 1)
                sy = np.clip(iy - np.floor(self.dy[k] / self.cellside + 0.5)
                             .astype(int), 0, ny - 1)
                self.frac[k] = self.frac[k][:, sx, sy]
        # Provenance: part of each layer from each source (as frac)
        self.sources = list(steps[-1].get('prov', {}))
        self.prov = None
        if self.sources and all('prov' in s for s in steps[1:]):
            self.prov = np.array([[s['prov'][t] for t in self.sources]
                                  if 'prov' in s else
                                  np.zeros((len(self.sources), nx, ny))
                                  for s in steps])  # (n, nsrc, nx, ny)
            if self.lateral:
                for k in range(n):
                    sx = np.clip(ix - np.floor(self.dx[k] / self.cellside +
                                               0.5).astype(int), 0, nx - 1)
                    sy = np.clip(iy - np.floor(self.dy[k] / self.cellside +
                                               0.5).astype(int), 0, ny - 1)
                    self.prov[k] = self.prov[k][:, sx, sy]
        # Facies class of the deposit of each step (as frac)
        self.facies = None
        if all('facies' in s for s in steps[1:]) and len(steps) > 1:
            self.facies = np.array([s['facies'] if 'facies' in s else
                                    np.zeros((nx, ny)) for s in steps])
            if self.lateral:
                for k in range(n):
                    sx = np.clip(ix - np.floor(self.dx[k] / self.cellside +
                                               0.5).astype(int), 0, nx - 1)
                    sy = np.clip(iy - np.floor(self.dy[k] / self.cellside +
                                               0.5).astype(int), 0, ny - 1)
                    self.facies[k] = self.facies[k][sx, sy]
        self.sea = np.array([s.get('sea', 0.0) for s in steps])
        # TOC of the deposit of each step ([organic]), (n, nx, ny)
        self.toc = np.array([s['toc'] for s in steps]) \
            if all('toc' in s for s in steps) else None
        self.time = np.array([s['time'] for s in steps])
        self.unit = np.array([s['unit'] for s in steps[1:]]) \
            if all('unit' in s for s in steps[1:]) and len(steps) > 1 \
            else None                              # (n-1, nx, ny)

    def thickness(self):
        return np.diff(self.surf, axis=0)          # (n-1, nx, ny)

    def default_sections(self):
        """(west-east row y, south-north column x) in km: the grid centre"""
        cs = self.cellside / 1000
        return round(self.ny * cs / 2, 2), round(self.nx * cs / 2, 2)


# ------------------------------------------------------------- measures

def shoreline_x(top, sea, cellside):
    """Mean x (km) of the first node below sea level along each row"""
    xs = []
    for iy in range(top.shape[1]):
        wet = np.nonzero(top[:, iy] < sea)[0]
        if wet.size:
            xs.append(wet[0] * cellside / 1000)
    return np.mean(xs) if xs else np.nan


HOURS = 1000 * 365.25 * 24  # in 1 ka


def short_run(r):
    """The run lasts less than a year: times in hours"""
    return 0 < float(r.time[-1]) - float(r.time[0]) < 1e-3


def time_text(r, t):
    """A time (ka) with its unit"""
    if short_run(r):
        return f'{(float(t) - float(r.time[0])) * HOURS:.3g} h'
    return f'{t:g} ka'


def time_span(r):
    if short_run(r):
        return {'time span (hours)': '0 to ' + time_text(
            r, r.time[-1]).split()[0]}
    return {'time span (ka)': f'{r.time[0]:g} to {r.time[-1]:g}'}


def measures(r):
    """Measures of a result as an ordered dict of label: text"""
    th = r.thickness()
    tot = th.sum(axis=0)
    cs = r.cellside
    vol = th.clip(0).sum() * cs * cs
    comp = []
    for i, name in enumerate(r.names):
        v = (th.clip(0) * r.frac[1:, i]).sum() * cs * cs
        comp.append((name, v / vol if vol else 0))
    eroded = np.minimum(r.steps[-1]['top'] - r.steps[0]['top'],
                        0).sum() * cs * cs
    m = {
        **time_span(r),
        'sea level (m)': f'{r.sea[0]:g} to {r.sea[-1]:g}',
        'deposit volume (km3)': f'{vol / 1e9:.3f}',
        'net erosion volume (km3)': f'{-eroded / 1e9:.3f}',
        'area with > 1 m deposit (km2)':
            f'{(tot > 1).sum() * cs * cs / 1e6:.1f}',
        'max deposit thickness (m)': f'{tot.max():.1f}',
        'composition': ', '.join(f'{n} {p * 100:.0f} %' for n, p in comp),
    }
    if r.prov is not None:
        part = [(t, (th.clip(0) * r.prov[1:, i]).sum() * cs * cs)
                for i, t in enumerate(r.sources)]
        m['provenance (km3, part)'] = ', '.join(
            f'{t} {v / 1e9:.3f} ({v / vol * 100:.0f} %)' if vol else t
            for t, v in part)
        s = r.prov[1:].sum(axis=1)
        dep = th > 0.01
        m['provenance parts sum to 1'] = \
            f'within {np.abs(s[dep] - 1).max():.1e}' if dep.any() else 'n/a'
    s0 = shoreline_x(r.abs_top[0], r.sea[0], cs)
    s1 = shoreline_x(r.abs_top[-1], r.sea[-1], cs)
    if np.isfinite(s0) and np.isfinite(s1):
        m['mean shoreline x (km)'] = f'{s0:.2f} to {s1:.2f} ' \
            f'({"advance" if s1 > s0 else "retreat"} {abs(s1 - s0):.2f} km)'
    top = r.abs_top[-1]
    gy, gx = np.gradient(top, cs)[1], np.gradient(top, cs)[0]
    slope = np.hypot(gx, gy)
    dep = tot > 1
    if dep.any():
        m['median slope on the deposit (%)'] = \
            f'{np.median(slope[dep]) * 100:.2f}'
    throws = [(s['time'], s['throw']) for s in r.steps[1:] if 'throw' in s]
    if throws and any(t.any() for _, t in throws):
        dt = (r.time[-1] - r.time[0]) / max(len(r.steps) - 1, 1)

        def rate(t):
            sub = -t / dt
            return (f'max {sub.max():.2f} m/ka, '
                    f'{(sub > 0.1).sum() * cs * cs / 1e6:.0f} km2 > 0.1 m/ka')
        m['fault subsidence first step'] = rate(throws[0][1])
        m['fault subsidence last step'] = rate(throws[-1][1])
    last = r.steps[-1]
    if 'flex' in last:
        w = last['flex']
        m['flexural deflection at the end (m)'] = \
            f'{w.min():.2f} to {w.max():.2f} (mean {w.mean():.2f}; ' \
            'positive down)'
    if 'thermal' in last:
        t = last['thermal']
        m['thermal subsidence at the end (m)'] = \
            f'{t.min():.2f} to {t.max():.2f} (mean {t.mean():.2f})'
    if r.bs_subs is not None and len(r.bs_subs):
        y, d = r.bs_subs[-1], r.bs_thick[-1]
        k = len(r.bs_subs) // 2
        m['backstripped tectonic subsidence at the end (m)'] = \
            f'{y.min():.2f} to {y.max():.2f} (mean {y.mean():.2f}; ' \
            'water-loaded, positive down)'
        m['decompacted thickness (m)'] = \
            f'{r.time[k + 1]:g} ka: max {r.bs_thick[k].max():.2f}; end: ' \
            f'max {d.max():.2f}'
    if r.cement is not None and len(r.cement):
        th = np.clip(r.thickness(), 0, None)
        cem = (r.cement * th).sum(0)
        m['cemented part of the deposit at the end'] = \
            f'{cem.sum() / max(th.sum(), 1e-9) * 100:.0f} % ' \
            f'({cem.sum() * cs * cs / 1e9:.3f} km3)'
    if r.unit is not None:
        u = r.unit[-1]
        m['bedrock outcrop at the end (km2 per unit, 0: below all)'] = \
            ', '.join(f'{j}: {(u == j).sum() * cs * cs / 1e6:.1f}'
                      for j in range(int(u.max()) + 1))
    if r.lateral:
        for k, t in ((0, 'base'), (len(r.steps) // 2, 'mid-run layer')):
            m[f'lateral offset of the {t} (km)'] = \
                f'x {r.dx[k].min() / 1000:.2f} to {r.dx[k].max() / 1000:.2f}' \
                f', y {r.dy[k].min() / 1000:.2f} to ' \
                f'{r.dy[k].max() / 1000:.2f}'
    elif r.shift.any():
        k = len(r.steps) // 2
        thick = tot > 10
        m['horizon lowering by compaction'] = \
            f'max {r.shift.max():.2f} m' + (
                f'; {r.time[k]:g} ka horizon {r.shift[k][thick].mean():.2f} m '
                'where the deposit is > 10 m' if thick.any() else '')
    return m


# ------------------------------------------------------------- figure

def type_colors(r):
    out, j = [], 0
    for n in r.names:
        if n in TYPE_COLORS:
            out.append(TYPE_COLORS[n])
        else:
            out.append(OTHER_COLORS[j % len(OTHER_COLORS)])
            j += 1
    return out


def colours(r, k_from=1):
    """RGB of each deposit layer from its composition"""
    cols = np.array(type_colors(r))
    f = r.frac[k_from:]                              # (n, nsed, nx, ny)
    s = f.sum(axis=1, keepdims=True)
    f = np.where(s > 0, f / np.where(s > 0, s, 1), 0)
    return np.einsum('kixy,ic->kxyc', f, cols)


def draw_summary(fig, r, title='', ysec=None, xsec=None):
    """Draw the summary panels of result r on the matplotlib Figure fig"""
    from matplotlib.patches import Patch
    from matplotlib import colormaps

    cs = r.cellside / 1000
    ext = [0, r.nx * cs, 0, r.ny * cs]
    xk = np.arange(r.nx) * cs
    yk = np.arange(r.ny) * cs
    th = r.thickness()
    tot = th.sum(axis=0)
    rgb = colours(r)
    w = np.clip(th, 0, None)
    mean_rgb = (rgb * w[..., None]).sum(0) / np.maximum(w.sum(0), 1e-6)[..., None]
    mean_rgb[tot < 0.2] = 1.0
    dy, dx = r.default_sections()
    ysec = dy if ysec is None else ysec
    xsec = dx if xsec is None else xsec
    iy = min(max(int(round(ysec / cs)), 0), r.ny - 1)
    ix = min(max(int(round(xsec / cs)), 0), r.nx - 1)

    gs = fig.add_gridspec(3, 3, height_ratios=[1, 1, 1.1])
    ax = [fig.add_subplot(gs[0, i]) for i in range(3)]
    for a, k, t in ((ax[0], 0, 'Initial surface'),
                    (ax[1], -1, 'Final surface')):
        z = r.abs_top[k].T
        im = a.imshow(z, origin='lower', extent=ext, cmap='terrain',
                      vmin=min(z.min(), -50), vmax=max(z.max(), 50),
                      aspect='equal')
        if z.min() < r.sea[k] < z.max():
            a.contour(xk, yk, z, [r.sea[k]], colors='k', linewidths=1.2)
        a.set_title(f'{t} (t = {time_text(r, r.time[k])}, sea {r.sea[k]:g} m)')
        fig.colorbar(im, ax=a, shrink=0.8, label='m')
    im = ax[2].imshow(tot.T, origin='lower', extent=ext, cmap='viridis',
                      aspect='equal')
    if tot.min() < -1:
        ax[2].contour(xk, yk, tot.T, [-1], colors='r', linewidths=0.8)
    ax[2].set_title('Net deposit thickness (red: >1 m net erosion)')
    fig.colorbar(im, ax=ax[2], shrink=0.8, label='m')
    for a in ax:
        a.axhline(ysec, color='w', lw=0.8, ls='--')
        a.axvline(xsec, color='w', lw=0.8, ls='--')

    a = fig.add_subplot(gs[1, 0])
    if r.toc is not None:  # organic matter: TOC instead of composition
        toc = (r.toc[1:] * w).sum(0) / np.maximum(w.sum(0), 1e-6)
        toc = np.ma.masked_where(tot < 0.2, toc)
        top = max(float(np.percentile(toc.compressed(), 99)), 1.0) \
            if toc.count() else 1.0
        im = a.imshow(toc.T, origin='lower', extent=ext, cmap='YlOrBr',
                      vmin=0, vmax=top, aspect='equal')
        a.set_title('Deposit TOC (thickness-weighted)')
        fig.colorbar(im, ax=a, shrink=0.8, label='wt %')
    elif r.bs_subs is not None and len(r.bs_subs):  # Backstripping
        im = a.imshow(r.bs_subs[-1].T, origin='lower', extent=ext,
                      cmap='magma_r', aspect='equal')
        a.contour(xk, yk, r.abs_top[-1].T, [r.sea[-1]], colors='c',
                  linewidths=1.0)
        a.set_title('Backstripped tectonic subsidence (water-loaded)')
        fig.colorbar(im, ax=a, shrink=0.8, label='m, positive down')
    elif r.cement is not None and len(r.cement):  # Cementation
        th = np.clip(r.thickness(), 0, None)
        cf = (r.cement * th).sum(0) / np.maximum(th.sum(0), 1e-6)
        cf = np.ma.masked_where(th.sum(0) < 0.2, cf)
        im = a.imshow(cf.T, origin='lower', extent=ext, cmap='copper_r',
                      vmin=0, vmax=1, aspect='equal')
        a.contour(xk, yk, r.abs_top[-1].T, [r.sea[-1]], colors='c',
                  linewidths=1.0)
        a.set_title('Cemented part of the deposit at the end')
        fig.colorbar(im, ax=a, shrink=0.8, label='0-1')
    elif r.unit is not None:  # Bedrock units: the geological map
        u = r.unit[-1]
        n = int(r.unit.max()) + 1
        im = a.imshow(u.T, origin='lower', extent=ext, aspect='equal',
                      cmap=colormaps['tab10'].resampled(n), vmin=-0.5,
                      vmax=n - 0.5)
        a.contour(xk, yk, r.abs_top[-1].T, [r.sea[-1]], colors='k',
                  linewidths=1.0)
        a.set_title('Bedrock unit at the end (0: below all)')
        fig.colorbar(im, ax=a, shrink=0.8, ticks=range(n), label='unit')
    else:
        a.imshow(np.transpose(mean_rgb, (1, 0, 2)), origin='lower',
                 extent=ext, aspect='equal')
        a.set_title('Deposit composition (thickness-weighted)')
        a.legend(handles=[Patch(color=c, label=n)
                          for n, c in zip(r.names, type_colors(r))],
                 loc='upper right', fontsize=7)
    a = fig.add_subplot(gs[1, 1:])
    _section(a, r, xk, r.surf[:, :, iy], rgb[:, :, iy],
             f'West-east section at y = {ysec:g} km')
    a = fig.add_subplot(gs[2, :])
    _section(a, r, yk, r.surf[:, ix, :], rgb[:, ix, :],
             f'South-north section at x = {xsec:g} km')
    if title:
        fig.suptitle(title, fontsize=13)
    fig.tight_layout()


def _section(a, r, d, surf, col, title):
    from matplotlib.collections import PolyCollection
    n = surf.shape[0]
    every = max(1, n // 10)
    # each layer between two columns as one quadrilateral, all in one
    # collection (drawn in the same order as before)
    d = np.asarray(d, np.float64)
    lo, hi = surf[:-1], surf[1:]                   # (n-1, nd)
    thick = (hi - lo) >= 0.01
    keep = thick[:, :-1] | thick[:, 1:]            # (n-1, nd-1)
    kk, jj = np.nonzero(keep)
    if len(kk):
        verts = np.stack([
            np.stack([d[jj], lo[kk, jj]], -1),
            np.stack([d[jj + 1], lo[kk, jj + 1]], -1),
            np.stack([d[jj + 1], hi[kk, jj + 1]], -1),
            np.stack([d[jj], hi[kk, jj]], -1)], 1)
        a.add_collection(PolyCollection(verts, facecolors=col[kk, jj],
                                        linewidths=0))
    a.fill_between(d, surf[0], surf[0].min() - 10, color='0.85', lw=0)
    for k in range(0, n, every):
        a.plot(d, surf[k], color='k', lw=0.3)
    a.plot(d, surf[-1], color='k', lw=1)
    lo, hi = surf[0].min() - 10, surf.max()
    if lo - 0.2 * (hi - lo) < r.sea[-1] < hi + 0.2 * (hi - lo):
        a.axhline(r.sea[-1], color='b', lw=0.8, ls='--')
        title += ' (blue: final sea level)'
    a.set_ylim(lo, hi + 0.05 * (hi - lo))
    a.set_xlim(d[0], d[-1])
    a.set_xlabel('km')
    a.set_ylabel('m')
    a.set_title(title + f' (time lines every {every} steps)')


def figure(r, path, title='', ysec=None, xsec=None):
    """Write the summary figure of result r to a PNG file"""
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    fig = Figure(figsize=(14, 9.5))
    FigureCanvasAgg(fig)
    draw_summary(fig, r, title, ysec, xsec)
    fig.savefig(path, dpi=110)


# ------------------------------------------------------------- notes

def note_path(run_file):
    """NOTE.md beside a run file: the setting, analog and expected result"""
    return os.path.join(os.path.dirname(os.path.abspath(run_file)),
                        'NOTE.md')


def read_note(run_file):
    p = note_path(run_file)
    if os.path.isfile(p):
        with open(p, encoding='utf-8') as f:
            return f.read()
    return ''


# ------------------------------------------------------------- command line

def main(argv=None):
    ap = argparse.ArgumentParser(description='Measures and a summary '
                                 'figure for a SedArch result.')
    ap.add_argument('result', help='.grid or .gridb result file')
    ap.add_argument('--png', help='write the summary figure to this file')
    ap.add_argument('--title', default='', help='figure title')
    ap.add_argument('--section', nargs=2, type=float, metavar=('Y', 'X'),
                    help='west-east section at y and south-north section '
                    'at x (km); default the grid centre')
    a = ap.parse_args(argv)
    r = Result(a.result)
    for k, v in measures(r).items():
        print(f'  {k:34s} {v}')
    if a.png:
        y, x = a.section or (None, None)
        figure(r, a.png, a.title or r.title, y, x)


if __name__ == '__main__':
    main()
