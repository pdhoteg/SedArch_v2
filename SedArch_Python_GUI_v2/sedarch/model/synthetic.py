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
"""Synthetic wells and synthetic seismic of the final columns ([synthetic],
[[seismic]], [[well]]), made after the last step.

Each layer of a column (one per step) gets a porosity, a P-wave velocity and
a bulk density from its sediments:
  porosity   mean over the layer of phi0 exp(-z / c) (Athy, z the depth
             below the final surface; phi0 and c the thickness-weighted
             means of the sediments: [compaction] or the porosity and
             decay_length of [synthetic]; no decay length: a constant
             porosity)
  solid      matrix velocity Vm: time average (harmonic mean) of the
             sediments' matrix_velocity, weighted by their solid; grain
             density rho_m: their mean
  density    rho = phi rho_f + (1 - phi) rho_m
  velocity   Raymer-Hunt-Gardner V = (1 - phi)^2 Vm + phi Vf up to a
             porosity of 0.37; Wood's suspension 1/(rho V^2) =
             phi/(rho_f Vf^2) + (1 - phi)/(rho_m Vm^2) from 0.47; slowness
             linear in porosity in between
The impedance I = rho V; the reflection coefficient at the top of a layer
R = (I_below - I_above) / (I_below + I_above), above the deposit the sea (on
land no reflection), below it the basement (basement_velocity,
basement_density). Two-way time t is counted from the datum:
replacement_velocity above sea level, the fluid below it (water column),
then the layers. The trace is the sum of the reflection coefficients times
a zero-phase Ricker wavelet of peak frequency f, w(s) = (1 - 2 (pi f s)^2)
exp(-(pi f s)^2), at the exact time of each interface (normal incidence, no
multiples, no transmission loss).

[[seismic]] writes the traces of a region (x, y as in [[measure]]: a number
for the nearest node line, [min, max], or the whole grid; every n-th node)
to a SEG-Y file (rev 1, IEEE floats, big-endian, inline = row, crossline =
column, world coordinates in cm). [[well]] writes a LAS 2.0 log at the node
nearest to x, y: depth below the final surface every well_step metres down
to the basement, with elevation, two-way time, age (end of the step that
laid the layer down), porosity, velocity, density, impedance, the synthetic
trace at that time, the fraction of each sediment and, with [provenance],
the fraction from each source (PROV_<NAME>) and, with [[facies]], the
facies class of the layer (FACIES); its ~Well section also gives BASE
(deposit thickness), TBASE (two-way time of the basement), DATUM, SEA and,
with [[facies]], the names of the classes (FAC1, ...); with
[paleoEnvironment.classes] the environment class of each layer (ENV_CLASS)
and the names of the classes (ENV0, ENV1, ...).
"""

from __future__ import annotations

import math
import os
from dataclasses import dataclass

import numpy as np

from ..core.sediment_column import SedColumn
from ..errors import InputError
from ..io.numbers import format_g
from ..io.seismic_files import (LasCurve, LasParam, SegyTrace,
                                SeismicFileError, write_las, write_segy)
from ..numerics import REAL
from .measures import node_range
from .provenance import source_keyword

PI = 3.14159265358979323846
RAYMER_TOP = 0.37  # Raymer-Hunt-Gardner up to this porosity
WOOD_BASE = 0.47  # Wood's suspension from this porosity
WAVELET_CUT = 40.0  # Wavelet taken as 0 where (pi f s)^2 > this


def setup_synthetic(sy, comp_porosity, comp_decay, log):
    """Check the settings and fill the defaults (one value for all
    sediments, porosity from [compaction]). Raises InputError."""
    nsed = SedColumn.nsed

    def per_sed(v, what, default, need):
        v = np.asarray(v, REAL)
        if not len(v) and not need:
            v = np.full(nsed, REAL(default), REAL)
        elif len(v) == 1 and nsed > 1:
            v = np.full(nsed, v[0], REAL)
        if len(v) != nsed:
            raise InputError(f'[synthetic] {what} needs one value, or one '
                             f'per sediment ({nsed})')
        return v

    sy.matrix_velocity = per_sed(sy.matrix_velocity, 'matrix_velocity', 0,
                                 True)
    sy.grain_density = per_sed(sy.grain_density, 'grain_density', 2650,
                               False)
    if not len(sy.porosity):
        if not len(comp_porosity):
            raise InputError('[synthetic] needs porosity (and decay_length) '
                             'when there is no [compaction]')
        sy.porosity = np.array(comp_porosity, REAL)
        if not len(sy.decay):
            sy.decay = np.array(comp_decay, REAL)
    sy.porosity = per_sed(sy.porosity, 'porosity', 0, True)
    if len(sy.decay):
        sy.decay = per_sed(sy.decay, 'decay_length', 0, True)
    for i in range(nsed):
        if not sy.matrix_velocity[i] > sy.fluid_velocity or \
                not sy.grain_density[i] > sy.fluid_density or \
                not (sy.porosity[i] >= 0 and sy.porosity[i] < 1) or \
                (len(sy.decay) and not sy.decay[i] > 0):
            raise InputError(
                f'[synthetic] sediment {i + 1}: matrix_velocity and '
                'grain_density above those of the fluid, porosity 0 or more '
                'and below 1, decay_length above 0')
    if not sy.fluid_velocity > 0 or not sy.fluid_density > 0 or \
            not sy.basement_velocity > 0 or not sy.basement_density > 0 or \
            not sy.replacement_velocity > 0:
        raise InputError('[synthetic] velocities and densities must be '
                         'above 0')
    if not sy.frequency > 0 or not sy.sample_interval > 0 or \
            sy.sample_interval > 65 or sy.length < 0 or \
            not sy.well_step > 0:
        raise InputError('[synthetic] frequency, sample_interval (at most '
                         '65 ms) and well_step must be above 0, length 0 or '
                         'more')
    f = float(REAL(sy.frequency))
    if f * float(REAL(sy.sample_interval)) * 1e-3 > 0.25:
        print(f'WARNING: [synthetic] sample_interval '
              f'{format_g(sy.sample_interval)} ms is coarse for a '
              f'{format_g(sy.frequency)} Hz wavelet (aliasing; at most '
              f'{format_g(REAL(REAL(250) / REAL(sy.frequency)))} ms)',
              file=log)
    for s in sy.seismic:
        if not s.every >= 1 or s.every != math.floor(s.every):
            raise InputError(f"[[seismic]] '{s.file}': every must be a "
                             'whole number, 1 or more')
    if not sy.seismic and not sy.wells:
        print('WARNING: [synthetic] without [[seismic]] or [[well]]: '
              'nothing is written', file=log)


def _raymer(phi, vm, vf):
    return (1 - phi) * (1 - phi) * vm + phi * vf


def _wood(phi, vm, rhom, vf, rhof):
    rho = phi * rhof + (1 - phi) * rhom
    comp = phi / (rhof * vf * vf) + (1 - phi) / (rhom * vm * vm)
    return math.sqrt(1.0 / (rho * comp))


def _velocity(phi, vm, rhom, vf, rhof):
    if phi <= RAYMER_TOP:
        return _raymer(phi, vm, vf)
    if phi >= WOOD_BASE:
        return _wood(phi, vm, rhom, vf, rhof)
    a = (phi - RAYMER_TOP) / (WOOD_BASE - RAYMER_TOP)
    s = (1 - a) / _raymer(RAYMER_TOP, vm, vf) + \
        a / _wood(WOOD_BASE, vm, rhom, vf, rhof)
    return 1.0 / s


def _ricker(s, f):
    a = PI * f * s
    a *= a
    if a > WAVELET_CUT:
        return 0.0
    return (1 - 2 * a) * math.exp(-a)


@dataclass
class _Layer:
    index: int  # in the column
    z: float  # depth of its top below the final surface (m)
    h: float  # thickness (m)
    phi: float
    v: float
    rho: float
    t: float  # two-way time of its top (s)


class _Model:
    """Elastic model of the columns and their traces"""

    def __init__(self, sy, columns, top, sealevel, cellside, xorigin,
                 yorigin, rotation):
        self.sy = sy
        self.columns = columns
        self.top = top
        self.sealevel = REAL(sealevel)
        self.cellside = float(REAL(cellside))
        self.xorigin = float(REAL(xorigin))
        self.yorigin = float(REAL(yorigin))
        self.rotation = REAL(rotation)
        self.nsed = SedColumn.nsed
        self.datum = 0.0
        self.freq = float(REAL(sy.frequency))
        self.vf = float(REAL(sy.fluid_velocity))
        self.rhof = float(REAL(sy.fluid_density))
        self.vr = float(REAL(sy.replacement_velocity))
        self.por = [float(x) for x in sy.porosity]
        self.dec = [float(x) for x in sy.decay]
        self.gd = [float(x) for x in sy.grain_density]
        self.vm = [float(x) for x in sy.matrix_velocity]
        # Impedances of the sea and the basement (float products)
        self.iw = float(REAL(REAL(sy.fluid_density) *
                             REAL(sy.fluid_velocity)))
        self.ib = float(REAL(REAL(sy.basement_density) *
                             REAL(sy.basement_velocity)))

    def time_to(self, z):
        """Two-way time (s) from the datum down to elevation z"""
        sea = float(self.sealevel)

        def a(e):
            return (e - sea) / self.vr if e > sea else (e - sea) / self.vf
        return 2 * (a(self.datum) - a(z))

    def layers(self, ix, iy):
        """Layers of column (ix, iy), top down (those with a thickness), and
        the time of the basement (s)"""
        out = []
        col = self.columns(ix, iy)
        top = float(self.top[ix, iy])
        t = self.time_to(top)
        z = 0.0
        vf, rhof = self.vf, self.rhof
        decay = bool(self.dec)
        por, dec, gd, vmat = self.por, self.dec, self.gd, self.vm
        for layer in range(len(col.layers) - 1, 0, -1):
            sed = col.layers[layer]
            h = phi0 = c = rhom = slow = 0.0
            for i in range(self.nsed):
                th = float(sed[i])
                if not th > 0:
                    continue
                h += th
                phi0 += th * por[i]
                if decay:
                    c += th * dec[i]
                rhom += th * gd[i]
                slow += th / vmat[i]
            if not h > 0:
                continue
            phi0 /= h
            c /= h
            rhom /= h
            vm = h / slow
            phi = phi0
            if decay and c > 0:
                phi = phi0 * c / h * math.exp(-z / c) * (1 - math.exp(-h / c))
            rho = phi * rhof + (1 - phi) * rhom
            v = _velocity(phi, vm, rhom, vf, rhof)
            out.append(_Layer(layer, z, h, phi, v, rho, t))
            t += 2 * h / v
            z += h
        return out, t

    def spikes(self, ix, iy, ls, tbase):
        """Reflection spikes (time, coefficient) of a column"""
        out = []
        iw, ib = self.iw, self.ib
        # Above the deposit: the sea, or on land the first layer itself
        if self.top[ix, iy] < self.sealevel:
            above = iw
        else:
            above = ib if not ls else ls[0].rho * ls[0].v
        for lay in ls:
            i = lay.rho * lay.v
            if i != above:
                out.append((lay.t, (i - above) / (i + above)))
            above = i
        if ib != above:
            out.append((tbase, (ib - above) / (ib + above)))
        return out

    def amplitude(self, sp, t):
        s = 0.0
        for st, r in sp:
            s += r * _ricker(t - st, self.freq)
        return s

    def trace(self, sp, ns, dt):
        acc = [0.0] * ns
        f = self.freq
        half = math.sqrt(WAVELET_CUT) / (PI * f)
        for st, r in sp:
            j0 = max(0, int(math.ceil((st - half) / dt)))
            j1 = min(ns - 1, int(math.floor((st + half) / dt)))
            for j in range(j0, j1 + 1):
                acc[j] += r * _ricker(j * dt - st, f)
        return np.array(acc, np.float32)

    def world(self, ix, iy):
        rot = float(-self.rotation) * PI / 180.0
        c, s = math.cos(rot), math.sin(rot)
        x = (ix * c - iy * s) * self.cellside + self.xorigin
        y = (ix * s + iy * c) * self.cellside + self.yorigin
        return x, y


def _fixed(v, prec):
    return '%.*f' % (prec, float(v))


def write_synthetics(sy, columns, top, sealevel, cellside, xorigin, yorigin,
                     rotation, layers, times, folder, log,
                     sources=(), facies=None, env=None) -> bool:
    """Make the synthetics and write their files; report to log. layers,
    times: layer counts of the columns at the start and at the end of each
    step, and the times (ka) of those (empty: no ages); sources: the
    [provenance] sources (copies of each grain class; empty: none);
    facies: the Facies of [[facies]] (None: none); env: the EnvClasses of
    [paleoEnvironment.classes] (None: none). Returns False if a file cannot
    be written."""
    m = _Model(sy, columns, top, sealevel, cellside, xorigin, yorigin,
               rotation)
    nx, ny = columns.nx, columns.ny
    m.datum = float(REAL(sy.datum)) if sy.has_datum else \
        max(float(REAL(sealevel)), float(top.max()))
    si = REAL(sy.sample_interval)
    dt = float(si) * 1e-3
    half = math.sqrt(WAVELET_CUT) / (PI * m.freq)

    # Trace length: to the deepest basement plus the wavelet
    tmax = 0.0
    cache = {}
    for iy in range(ny):
        for ix in range(nx):
            ls, tb = m.layers(ix, iy)
            cache[ix, iy] = (ls, tb)
            tmax = max(tmax, tb)
    if sy.length > 0:
        ns = int(math.floor(float(REAL(REAL(sy.length) / si)) + 1e-6)) + 1
    else:
        ns = int(math.ceil((tmax + half) / dt)) + 1
    ns = min(ns, 65535)

    print(f'\nSynthetics: Ricker {format_g(sy.frequency)} Hz, {ns} samples '
          f'of {format_g(si)} ms, datum {_fixed(m.datum, 2)} m', file=log)
    ok = True
    for s in sy.seismic:
        every = int(s.every)
        x0, x1 = node_range(s.has_x, s.x0, s.x1, cellside, nx)
        y0, y1 = node_range(s.has_y, s.y0, s.y1, cellside, ny)
        traces = []
        for iy in range(y0, y1 + 1, every):
            for ix in range(x0, x1 + 1, every):
                ls, tb = cache[ix, iy]
                sp = m.spikes(ix, iy, ls, tb)
                x, y = m.world(ix, iy)
                traces.append(SegyTrace(iy + 1, ix + 1, x, y,
                                        float(top[ix, iy]),
                                        m.trace(sp, ns, dt)))
        text = [
            'SEDARCH SYNTHETIC SEISMIC: NORMAL INCIDENCE, NO MULTIPLES',
            'ZERO-PHASE RICKER WAVELET, PEAK FREQUENCY ' +
            _fixed(sy.frequency, 1) + ' HZ',
            'SAMPLE INTERVAL ' + _fixed(si, 3) + f' MS, {ns} SAMPLES, TIME '
            'ZERO AT THE DATUM',
            'DATUM ELEVATION ' + _fixed(m.datum, 2) + ' M, SEA LEVEL ' +
            _fixed(REAL(sealevel), 2) + ' M',
            'INLINE = GRID ROW (BYTES 189-192), CROSSLINE = GRID COLUMN '
            '(193-196)',
            'CDP X, Y (BYTES 181-188): WORLD COORDINATES (M), SCALAR -100',
            'SURFACE ELEVATION (BYTES 45-48), SCALAR -100',
            'GRID CELL SIDE ' + _fixed(REAL(cellside), 2) + ' M, ROTATION ' +
            _fixed(REAL(rotation), 2) + ' DEG',
            'SAMPLES: IEEE FLOAT (FORMAT 5), BIG-ENDIAN',
            f'TRACES: {len(traces)}']
        text += [''] * (39 - len(text))
        text.append('END TEXTUAL HEADER')
        path = os.path.join(folder, s.file)
        try:
            write_segy(path, text, float(si), traces)
        except SeismicFileError as e:
            print(f'ERROR: {e}', file=log)
            ok = False
            continue
        print(f"  seismic '{path}': {len(traces)} trace(s), rows {y0 + 1}-"
              f'{y1 + 1}, columns {x0 + 1}-{x1 + 1}', file=log)

    # Step that laid each layer down: the first step k whose deposit (the
    # layers below the fewest a column had from k on) holds it
    ngroup = SedColumn.group_size()
    nclass = SedColumn.num_classes()
    nsrc = len(sources) if ngroup > 1 else 0
    nan = math.nan
    step = REAL(sy.well_step)
    for w in sy.wells:
        ix = node_range(True, w.x, w.x, cellside, nx)[0]
        iy = node_range(True, w.y, w.y, cellside, ny)[0]
        ls, tb = cache[ix, iy]
        sp = m.spikes(ix, iy, ls, tb)
        col = columns(ix, iy)
        nlay = len(col.layers)
        age = [nan] * nlay
        if layers and len(layers) == len(times):
            nk = len(layers)
            tops = [0] * nk
            fewest = nlay
            for k in range(nk - 1, -1, -1):
                fewest = min(fewest, int(REAL(layers[k][ix, iy] +
                                              REAL(0.5))))
                tops[k] = fewest - 1
            for layer in range(1, nlay):
                for k in range(1, nk):
                    if tops[0] < layer <= tops[k]:
                        age[layer] = float(REAL(times[k]))
                        break
        total = 0.0 if not ls else ls[-1].z + ls[-1].h
        nd = int(math.floor(total / float(step) + 1e-6)) + 1
        c = [LasCurve('DEPT', 'M', 'Depth below the final surface'),
             LasCurve('ELEV', 'M', 'Elevation'),
             LasCurve('TWT', 'MS', 'Two-way time from the datum'),
             LasCurve('AGE', 'KA', 'End of the step that laid the layer '
                      'down'),
             LasCurve('PHI', 'V/V', 'Porosity'),
             LasCurve('VP', 'M/S', 'P-wave velocity'),
             LasCurve('RHOB', 'KG/M3', 'Bulk density'),
             LasCurve('AI', 'KPA.S/M', 'Acoustic impedance (1e3 kg/m2/s)'),
             LasCurve('SYN', '', 'Synthetic trace at TWT')]
        for i in range(nclass):
            c.append(LasCurve(f'SED{i + 1}', 'V/V',
                              f'Fraction of sediment {i + 1}'))
        for t in range(nsrc):
            c.append(LasCurve(source_keyword(sources[t]), 'V/V',
                              f'Fraction from source {sources[t]}'))
        fac = facies.codes[iy * nx + ix] if facies is not None else None
        if fac is not None:
            c.append(LasCurve('FACIES', '',
                              'Facies class (FAC parameters; 0: none)'))
            cfac = c[-1]
        cls = env.codes[iy * nx + ix] if env is not None else None
        if cls is not None:
            c.append(LasCurve('ENV_CLASS', '', 'Environment class (ENV '
                              'parameters; 0: none)'))
            cenv = c[-1]
        ztop = float(top[ix, iy])
        li = 0
        for k in range(nd):
            d = k * float(step)
            while li + 1 < len(ls) and d >= ls[li].z + ls[li].h:
                li += 1
            c[0].values.append(d)
            c[1].values.append(ztop - d)
            if not ls:
                t = m.time_to(ztop)
                c[2].values.append(t * 1e3)
                for q in range(3, 8):
                    c[q].values.append(nan)
                c[8].values.append(m.amplitude(sp, t))
                for q in range(9, len(c)):
                    c[q].values.append(nan)
                continue
            lay = ls[li]
            t = lay.t + 2 * min(d - lay.z, lay.h) / lay.v
            c[2].values.append(t * 1e3)
            c[3].values.append(age[lay.index])
            c[4].values.append(lay.phi)
            c[5].values.append(lay.v)
            c[6].values.append(lay.rho)
            c[7].values.append(lay.rho * lay.v * 1e-3)
            c[8].values.append(m.amplitude(sp, t))
            sed = col.layers[lay.index]
            for i in range(nclass):
                v = 0.0
                for t in range(ngroup):
                    v += float(sed[i * ngroup + t])
                c[9 + i].values.append(v / lay.h)
            for t in range(nsrc):
                v = 0.0
                for i in range(nclass):
                    v += float(sed[i * ngroup + t])
                c[9 + nclass + t].values.append(v / lay.h)
            if fac is not None:
                cfac.values.append(float(fac[lay.index])
                                   if lay.index < len(fac) else 0.0)
            if cls is not None:
                cenv.values.append(float(cls[lay.index])
                                   if lay.index < len(cls) else 0.0)
        wx, wy = m.world(ix, iy)
        path = os.path.join(folder, w.file or w.name + '.las')
        params = [
            LasParam('BASE', 'M', total,
                     'DEPOSIT THICKNESS (TOP OF THE BASEMENT)'),
            LasParam('TBASE', 'MS', tb * 1e3, 'TWO-WAY TIME OF THE BASEMENT'),
            LasParam('DATUM', 'M', m.datum, 'ELEVATION OF TIME ZERO'),
            LasParam('SEA', 'M', float(REAL(sealevel)),
                     'SEA LEVEL AT THE END')]
        if fac is not None:
            for k, name in enumerate(facies.names()):
                params.append(LasParam(f'FAC{k + 1}', '', float(k + 1), name))
        if cls is not None:
            for k, name in enumerate(env.names()):
                params.append(LasParam(f'ENV{k}', '', float(k), name))
        try:
            write_las(path, w.name, wx, wy, float(step), params, c)
        except SeismicFileError as e:
            print(f'ERROR: {e}', file=log)
            ok = False
            continue
        print(f"  well {w.name} '{path}': column {ix + 1}, row {iy + 1}, "
              f'{_fixed(total, 2)} m of deposit, basement at '
              f'{_fixed(tb * 1e3, 1)} ms', file=log)
    return ok
