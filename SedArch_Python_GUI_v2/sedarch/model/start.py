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
"""The starting state of a run and the start of its result file (stage 7).

A new run starts from its bathymetry (a map, or a surface imported from
points) on a basement of the [sediments] base_fractions, at [time] start
(default 0), with the initial_tectonics as the movement of structure so
far. A run that continues an earlier result (continue_from) starts from the
state at its end: the surfaces of its steps are put where they lie at the
end of that run (each surface plus the TECTONICS of the last step, less its
HORIZON_SHIFT), and the layers are built again from one surface to the
next, each with the SED fractions of its step taken at the node it was
written at (HORIZON_DX, HORIZON_DY). The maps of its last step that a
process carries on (TECTONICS, the structure maps, the wave, current,
sheet-flow and turbidity maps) are those of the new run at its start.

The result file starts with the header (TITLE, SED_DIAMETERS, CELLSIDE,
XORIGIN, YORIGIN, ROTATION) and the layers of the starting state: the
basement and, with continue_from, every step of the earlier result again
(FILE_FORMATS.md section 5). Nothing here is fitted to an earlier version:
the record order is that of the result format.
"""

from __future__ import annotations

import os
import sys

import numpy as np

from ..config import RunConfig
from ..core.curves import Curve
from ..core.strata import Strata
from ..errors import InputError
from ..io.numbers import format_g
from ..io.records import Record, RecordWriter, read_records
from ..io.result_file import read_result
from ..numerics import REAL
from .provenance import expand_provenance, setup_provenance, into_source
from .state import (KEPT_MAPS, ModelState, OTHER_MAPS, _check_map_sizes,
                    _Header, _import_bathymetry, _known, _write_layer)

# Maps of the last step of an earlier result that the new run carries on,
# and the field of the state each goes to
_CARRIED_FIELDS = (('WAVE_ERG_MAP', 'wave_energy'),
                   ('WAVE_ERGVX_MAP', 'wave_energy_x'),
                   ('WAVE_ERGVY_MAP', 'wave_energy_y'),
                   ('WAVE_CUR_VX_MAP', 'current_x'),
                   ('WAVE_CUR_VY_MAP', 'current_y'),
                   ('SFLOW_DISCHARGE_MAP', 'sheet_discharge'),
                   ('SFLOW_DEPTH_MAP', 'sheet_depth'),
                   ('TURBIDITY_MAP', 'turbidity'))
_KEPT_FIELDS = (('FAULT_THROW', 'carried_fault_throw'),
                ('FAULT_BURIED', 'carried_fault_buried'),
                ('FLEX_DEFLECTION', 'carried_flexure'),
                ('THERMAL_SUBS', 'carried_thermal'),
                ('SALT_THICKNESS', 'carried_salt_thickness'),
                ('SALT_ROOF', 'carried_salt_roof'))


def start_output(path: str, hdr: _Header) -> RecordWriter:
    """A new result file (path; '' the standard output) with its header"""
    if path:
        parent = os.path.dirname(path)
        if parent:
            os.makedirs(parent, exist_ok=True)
    out = RecordWriter(path)
    out.start()
    out.write(Record('TITLE', hdr.title))
    out.write(Record('SED_DIAMETERS', None if hdr.diameters is None else
                     np.asarray(hdr.diameters, REAL)))
    out.write(Record('CELLSIDE', REAL(hdr.cellside)))
    out.write(Record('XORIGIN', REAL(hdr.xorigin)))
    out.write(Record('YORIGIN', REAL(hdr.yorigin)))
    out.write(Record('ROTATION', REAL(hdr.rotation)))
    return out


def _reserve(cfg, layers):
    """Layers to make room for at once: those of the start only; the store
    then grows by core.strata.BLOCK layers as the stage 6 code did. Room for
    the whole run at once changes the memory layout of the layers, and with
    it the rounding of sums over them (about 1e-18 m), which rivers and
    waves can grow into different results; the layout of the stage 6 code
    keeps the results the same as before"""
    return int(layers)


def _sealevel_curve(cfg, t0) -> Curve:
    """The sea-level curve of the run. [time] sealevel alone (no curve)
    holds the sea at that level"""
    c = cfg.time.sealevel_curve
    if not len(c) and cfg.time.sealevel is not None:
        c = Curve([float(t0)], [float(cfg.time.sealevel)])
        cfg.time.sealevel_curve = c
    return c


def _initial_sea(cfg, curve, t0, log):
    """Sea level of the starting layer: [time] sealevel, the initial sea
    level (FILE_FORMATS.md), or without it the curve at the start"""
    at = REAL(curve(t0)) + REAL(0)  # + 0: no sea level of -0
    if cfg.time.sealevel is None:
        return at
    sea = REAL(cfg.time.sealevel) + REAL(0)
    if len(curve) and sea != at:
        print(f'Note: [time] sealevel = {format_g(sea)} m is the sea level '
              f'of the starting layer; the curve is at {format_g(at)} m at '
              f'{format_g(t0)} ka, and the steps follow the curve', file=log)
    return sea


def initial_state(cfg: RunConfig, log=sys.stderr) -> ModelState:
    """The starting state of a run; writes the start of the result file.
    Raises InputError."""
    if cfg.continue_from:
        return _continued(cfg, log)
    return _new_run(cfg, log)


def _new_run(cfg, log) -> ModelState:
    g = cfg.grid
    if cfg.diameters is None or cfg.base_fractions is None:
        raise InputError('[sediments] diameters and base_fractions are '
                         'needed (config.py checks this when it reads the '
                         'run file)')
    hdr = _Header(cfg.title or '', np.asarray(cfg.diameters, REAL),
                  REAL(g.cellside), REAL(g.xorigin), REAL(g.yorigin),
                  REAL(g.rotation))
    if cfg.bathymetry is not None:
        top = np.array(cfg.bathymetry, REAL)
    elif cfg.bathymetry_file:
        top = np.array(_import_bathymetry(cfg, hdr, log), REAL)
    else:
        raise InputError('the run needs a [bathymetry] (or continue_from)')
    if top.ndim != 2 or min(top.shape) < 1:
        raise InputError('the bathymetry must be a map')
    if not np.isfinite(top).all():
        raise InputError('the bathymetry has values that are not numbers')
    nx, ny = top.shape
    if cfg.testing.start_shake > 0:  # the check run: the bathymetry shaken
        top = (top + _noise(top.shape, cfg.testing.start_shake)).astype(REAL)
        print('Check run: the bathymetry is shaken by up to '
              f'{format_g(REAL(cfg.testing.start_shake))} m', file=log)
    tect = np.zeros((0, 0), REAL) if cfg.initial_tectonics is None else \
        np.array(cfg.initial_tectonics, REAL)
    _check_map_sizes(cfg, top, tect)

    nclass = len(cfg.diameters)
    fractions = np.asarray(cfg.base_fractions, np.float64)
    if fractions.shape[-1] != nclass:
        raise InputError(f'[sediments] base_fractions has '
                         f'{fractions.shape[-1]} value(s) for {nclass} '
                         'diameters')
    if fractions.ndim == 3 and fractions.shape[:2] != (nx, ny):
        raise InputError(f'base_fractions maps have {fractions.shape[0]} x '
                         f'{fractions.shape[1]} nodes, the bathymetry '
                         f'{nx} x {ny}')
    # Where the fractions are all 0 the sediments have equal parts
    # (FILE_FORMATS.md, [sediments] base_fractions)
    total = fractions.sum(axis=-1)
    fractions = np.where((total > 0)[..., None], fractions,
                         1.0 / nclass) if fractions.ndim == 3 else \
        (fractions if total > 0 else np.full(nclass, 1.0 / nclass))

    diameters = np.asarray(cfg.diameters, REAL)
    ncopy = 1
    if cfg.provenance.on:
        setup_provenance(cfg, nclass, log)
        ncopy = len(cfg.provenance.sources)
        basement = cfg.provenance.sources.index(cfg.provenance.basement)
        if fractions.ndim == 1:
            fractions = into_source(fractions, basement, ncopy).astype(
                np.float64)
        else:
            f = np.zeros((nx, ny, nclass * ncopy))
            f[:, :, basement::ncopy] = fractions
            fractions = f
    t0 = REAL(cfg.time.start if cfg.time.start is not None else 0)
    curve = _sealevel_curve(cfg, t0)
    strata = Strata(nx, ny, fractions, ncopy, _reserve(cfg, 1))
    out = start_output(cfg.resolve(cfg.output), hdr)
    if cfg.provenance.on:
        diameters = np.asarray(expand_provenance(cfg, diameters), REAL)

    sea0 = _initial_sea(cfg, curve, t0, log)
    bathy = top.copy()  # the surface of layer 0 is the bathymetry given
    if tect.size:
        top = (top.astype(np.float64) + tect).astype(REAL)
    maps = {'TECTONICS': tect} if tect.size else {}
    keys = _write_layer(cfg, out, 0, t0, sea0, bathy, strata, None,
                        maps, {})
    written = ['TECTONICS'] if tect.size else []
    s = ModelState(strata=strata, top=top, cellside=hdr.cellside, time=t0,
                   sealevel_curve=curve, writer=out, numlayers=1,
                   diameters=diameters, tectonics=tect,
                   xorigin=hdr.xorigin, yorigin=hdr.yorigin,
                   rotation=hdr.rotation)
    s.carried = frozenset(written + _kept_written(cfg, tect, {}))
    s.start_keys = keys
    s.surfaces_written = [bathy]
    _say_start(s, log)
    return s


def _kept_written(cfg, tect, kept):
    """Names of the KEPT_MAPS _write_layer writes"""
    if not tect.size:
        return []
    from ..processes.isostasy import flexure_on, thermal_on
    on = (any(f.factor != 0 for f in cfg.faults), flexure_on(cfg.flexure),
          thermal_on(cfg.thermal))
    out = []
    for key, o in zip(KEPT_MAPS, on):
        k = kept.get(key)
        if (k is not None and k.shape == tect.shape) or o:
            out.append(key)
    return out


def _offsets(res, k, cellside):
    """Offsets in cells (dx, dy) of the deposit of step k, or None"""
    if not res.dx.size or k >= res.dx.shape[-1]:
        return None
    d = res.dx[..., k] if res.dx.ndim == 3 else None
    e = res.dy[..., k] if res.dy.ndim == 3 else None
    if d is None or e is None:
        return None
    c = float(cellside)
    return (np.rint(np.asarray(d, np.float64) / c).astype(np.int64),
            np.rint(np.asarray(e, np.float64) / c).astype(np.int64))


def _moved(f, off):
    """Fractions (nx, ny, n) taken at the node each deposit was written at:
    (ix, iy) less the offset in cells, kept inside the grid"""
    if off is None:
        return f
    nx, ny = f.shape[:2]
    ix = np.clip(np.arange(nx)[:, None] - off[0], 0, nx - 1)
    iy = np.clip(np.arange(ny)[None, :] - off[1], 0, ny - 1)
    return f[ix, iy]


def _last_maps(path):
    """The maps of the last layer of a result, by name (every record after
    its last TIME that holds a map)"""
    maps = {}
    for r in read_records(path):
        if r.keyword == 'TIME':
            maps = {}
        elif r.has_numbers and r.value.ndim == 2:
            maps[r.keyword] = r.value
    return maps


def _continued(cfg, log) -> ModelState:
    path = cfg.resolve(cfg.continue_from)
    res = read_result(path, log)
    if not res.diameters.size:
        raise InputError(f"'{path}' gives no SED_DIAMETERS; a run can "
                         'continue only from a result with sediment sizes')
    layers = res.layers
    nsed = len(layers[0].sed)
    if nsed != len(res.diameters):
        raise InputError(f"'{path}': {nsed} sediment map(s) and "
                         f'{len(res.diameters)} diameters')
    if cfg.provenance.on:
        setup_provenance(cfg, nsed, log)  # refuses continue_from
    geo = res.geometry
    hdr = _Header(cfg.title if cfg.title is not None else res.title,
                  np.asarray(res.diameters, REAL),
                  REAL(geo.get('CELLSIDE', cfg.grid.cellside)),
                  REAL(geo.get('XORIGIN', 0)), REAL(geo.get('YORIGIN', 0)),
                  REAL(geo.get('ROTATION', 0)))
    cfg.diameters = np.asarray(res.diameters, REAL)
    first = layers[0]
    nx, ny = first.surface.shape
    last = layers[-1]
    tect = last.maps.get('TECTONICS', np.zeros((0, 0), REAL))
    _check_map_sizes(cfg, first.surface, tect)

    # The basement: the fractions of the first step (equal parts where
    # they are all 0)
    f0 = np.stack([np.asarray(m, np.float64) for m in first.sed], axis=2)
    none = f0.sum(axis=2) <= 0
    f0[none] = 1.0 / nsed
    strata = Strata(nx, ny, f0, 1, _reserve(cfg, len(layers)))
    curve = _sealevel_curve(cfg, last.time)
    out = start_output(cfg.resolve(cfg.output), hdr)

    # The surfaces where they lie at the end of the earlier run
    end_tect = tect.astype(np.float64) if tect.size else 0.0
    n = len(layers)
    shift = res.shift
    where = []
    for k, lay in enumerate(layers):
        h = lay.surface.astype(np.float64) + end_tect
        if shift.ndim == 3 and k < shift.shape[-1]:
            h = h - shift[..., k].astype(np.float64)
        where.append(h)
    where[-1] = layers[-1].surface.astype(np.float64) + end_tect
    kept = {}
    written = []
    for k, lay in enumerate(layers):
        if k == 0:
            maps = dict(lay.maps)
        else:
            f = _moved(_known(np.stack([np.asarray(m, REAL) for m in lay.sed],
                                       axis=2), strata),
                       _offsets(res, k, hdr.cellside))
            strata.add_between(where[k - 1], where[k], f)
            maps = dict(lay.maps)
        kept = {key: lay.maps[key] for key in KEPT_MAPS if key in lay.maps}
        sed = None if k == 0 else \
            np.stack([np.asarray(m, REAL) for m in lay.sed], axis=2)
        t_ = lay.maps.get('TECTONICS', np.zeros((0, 0), REAL))
        # the last layer is the starting layer of this run: it records the
        # initial sea level of this run when it has one, as a new run does
        sea = lay.sealevel if k < n - 1 or cfg.time.sealevel is None else \
            REAL(cfg.time.sealevel) + REAL(0)
        keys = _write_layer(cfg, out, k, lay.time, sea, lay.surface,
                            strata, sed, maps, kept)
        if k == n - 1:
            written = (['TECTONICS'] if t_.size else []) + \
                _kept_written(cfg, t_, kept) + \
                [key for key in OTHER_MAPS
                 if key in maps and maps[key].size]
    top = (layers[-1].surface.astype(np.float64) + end_tect).astype(REAL)
    s = ModelState(strata=strata, top=top, cellside=hdr.cellside,
                   time=REAL(last.time), sealevel_curve=curve, writer=out,
                   numlayers=n, diameters=np.asarray(res.diameters, REAL),
                   tectonics=np.array(tect, REAL), xorigin=hdr.xorigin,
                   yorigin=hdr.yorigin, rotation=hdr.rotation)
    for key, name in _CARRIED_FIELDS:
        m = last.maps.get(key)
        if m is not None and m.size:
            setattr(s, name, np.array(m, REAL))
    for key, name in _KEPT_FIELDS:
        m = last.maps.get(key)
        if m is not None and m.size:
            setattr(s, name, np.array(m, REAL))
    s.carried = frozenset(written)
    # the times as decimals, so that no float32 rounding enters the clock
    s.elapsed_before = float(str(np.float32(last.time))) - \
        float(str(np.float32(first.time)))
    if any('FACIES' in lay.maps for lay in layers[1:]):
        s.facies_before = [
            _moved(np.asarray(lay.maps['FACIES']),
                   _offsets(res, k, hdr.cellside))
            if 'FACIES' in lay.maps else None
            for k, lay in enumerate(layers) if k > 0]
    s.start_keys = keys  # of the last layer, the start of this run
    # the maps that layer had in the earlier result, for those the first
    # layer of this run adds to it (model/simulation.py _fill_start)
    s.start_maps = _last_maps(path)
    s.surfaces_written = [np.array(lay.surface, REAL) for lay in layers]
    s.horizons_before = (res.shift, res.dx, res.dy)
    print(f"Continued from '{path}': {n} layer(s), the last at "
          f'{format_g(REAL(last.time))} ka', file=log)
    shake(s, cfg.testing.start_shake, log)
    _say_start(s, log)
    return s


# Seed of the shake of the starting surface in the check run (ASSUMED: any
# fixed number; the same seed gives the same shake)
SHAKE_SEED = 20261223


def _noise(shape, size):
    return np.random.default_rng(SHAKE_SEED).uniform(-float(size),
                                                     float(size), shape)


def shake(s, size, log):
    """The check run (stage 7 specification, section 2.4), continuing a
    result: the starting surface raised or lowered at every node by a
    random amount of up to size m, uniform, as a layer of the fractions at
    the top (it joins the deposit of the first step)"""
    if not size > 0:
        return
    old = s.top.astype(np.float64)
    new = old + _noise(old.shape, size)
    s.strata.add_between(old, new, s.strata.top_fractions())
    s.top = (s.top.astype(np.float64) + (new - old)).astype(REAL)
    print(f'Check run: the starting surface is shaken by up to '
          f'{format_g(REAL(size))} m', file=log)


def _say_start(s, log):
    nx, ny = s.top.shape
    print(f'Starting state: {nx} x {ny} nodes, {s.strata.nclass} '
          f'sediment(s), surface {format_g(REAL(s.top.min()))} to '
          f'{format_g(REAL(s.top.max()))} m at {format_g(s.time)} ka',
          file=log)


__all__ = ['initial_state', 'start_output']
