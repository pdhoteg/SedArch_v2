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
"""Model state and the initial state of a run.

The state is the sediment columns, the surface (`top`), the tectonics and
the maps the processes share (wave energy, wave currents, sheet flow,
turbidity). The initial state is built from the run settings: from the
bathymetry and basement fractions of a new run, or from the layers of an
earlier result (`continue_from`), whose last maps are carried on. The
output file starts with a header and the layers of the initial state.
"""

from __future__ import annotations

import math
import os
import sys
from dataclasses import dataclass, field

import numpy as np

from ..config import RunConfig
from ..core.column_grid import ColumnGrid
from ..core.sediment_column import SedColumn
from ..errors import InputError
from ..io import grid_data as gd
from ..io import grid_writer as gw
from ..io.numbers import format_g
from ..io.result_file import Result, ResultLayer, read_result
from ..io.surface_import import GridGeometry, import_surface
from ..io.surface_names import layer_surface_name
from ..numerics import REAL
from .provenance import expand_provenance, setup_provenance
from ..processes.isostasy import flexure_on, thermal_on

KEPT_MAPS = ('FAULT_THROW', 'FLEX_DEFLECTION', 'THERMAL_SUBS')
OTHER_MAPS = ('WAVE_ERG_MAP', 'WAVE_ERGVX_MAP', 'WAVE_ERGVY_MAP',
              'WAVE_CUR_VX_MAP', 'WAVE_CUR_VY_MAP', 'SFLOW_DISCHARGE_MAP',
              'SFLOW_DEPTH_MAP', 'TURBIDITY_MAP', 'SALT_THICKNESS',
              'SALT_ROOF')


def _empty_grid():
    return np.zeros((0, 0), REAL)


@dataclass
class ModelState:
    columns: ColumnGrid
    top: np.ndarray                 # surface (m), (nx, ny)
    cellside: REAL
    time: REAL                      # ka
    sealevel_curve: np.ndarray
    output: str                     # result file ("" = standard output)
    numlayers: int                  # layers of the initial state
    diameters: np.ndarray           # mm, one for each sediment or more
    tectonics: np.ndarray = field(default_factory=_empty_grid)
    wave_energy: np.ndarray = field(default_factory=_empty_grid)
    wave_energy_x: np.ndarray = field(default_factory=_empty_grid)
    wave_energy_y: np.ndarray = field(default_factory=_empty_grid)
    current_x: np.ndarray = field(default_factory=_empty_grid)
    current_y: np.ndarray = field(default_factory=_empty_grid)
    sheet_discharge: np.ndarray = field(default_factory=_empty_grid)
    # grid origin (m) and rotation (degrees) as written to the result
    xorigin: REAL = REAL(0)
    yorigin: REAL = REAL(0)
    rotation: REAL = REAL(0)
    sheet_depth: np.ndarray = field(default_factory=_empty_grid)
    turbidity: np.ndarray = field(default_factory=_empty_grid)
    wave_height: np.ndarray = field(default_factory=_empty_grid)
    # deposit (> 0) or scar (< 0) of slope failure in the step (m)
    slope_failure: np.ndarray = field(default_factory=_empty_grid)
    tide_velocity: np.ndarray = field(default_factory=_empty_grid)  # m/s
    pelagic: np.ndarray = field(default_factory=_empty_grid)  # rain (m)
    exposure: np.ndarray = field(default_factory=_empty_grid)  # ka exposed
    karst: np.ndarray = field(default_factory=_empty_grid)  # dissolved (m)
    cement: np.ndarray = field(default_factory=_empty_grid)  # cemented (m)
    toc: np.ndarray = field(default_factory=_empty_grid)  # wt %
    oxygen: np.ndarray = field(default_factory=_empty_grid)  # 0 to 1
    # unit at the top of the rock (bedrock units)
    bedrock_unit: np.ndarray = field(default_factory=_empty_grid)
    # stream-power erodibility factor of the bare rock (not written)
    rock_erodibility: np.ndarray = field(default_factory=_empty_grid)
    # landformDynamics: discharge (m3/s), river erosion and deposition (m)
    ld_discharge: np.ndarray = field(default_factory=_empty_grid)
    ld_erosion: np.ndarray = field(default_factory=_empty_grid)
    ld_deposition: np.ndarray = field(default_factory=_empty_grid)
    # landformDynamics rain (m/a) of the last sub-step, when it varies
    ld_rain: np.ndarray = field(default_factory=_empty_grid)
    # highEnergyEvents: sheet laid and shoreface eroded (m), flow depth (m)
    # and speed (m/s) of the last event of the step
    hee_deposit: np.ndarray = field(default_factory=_empty_grid)
    hee_erosion: np.ndarray = field(default_factory=_empty_grid)
    hee_flow_depth: np.ndarray = field(default_factory=_empty_grid)
    hee_speed: np.ndarray = field(default_factory=_empty_grid)
    # paleoEnvironment maps of the step, by name (in the order written)
    env_maps: dict = field(default_factory=dict)
    # names of the maps of the last step of the result continued from
    carried: frozenset = frozenset()
    carried_fault_throw: np.ndarray | None = None
    carried_flexure: np.ndarray | None = None
    carried_thermal: np.ndarray | None = None
    carried_salt_thickness: np.ndarray | None = None
    carried_salt_roof: np.ndarray | None = None
    # the surfaces of the initial state, as written
    surfaces_written: list = field(default_factory=list)
    # record of the explicit schemes (model/stability.py; None: none)
    stability: object = None

    @property
    def continued(self) -> bool:
        """Whether the run continues an earlier result"""
        return self.numlayers > 1


@dataclass
class _Header:
    title: str
    diameters: np.ndarray | None
    cellside: REAL
    xorigin: REAL
    yorigin: REAL
    rotation: REAL


def _import_bathymetry(cfg: RunConfig, hdr: _Header, log) -> np.ndarray:
    g = cfg.grid
    geom = GridGeometry()
    geom.xorigin = float(hdr.xorigin)
    geom.yorigin = float(hdr.yorigin)
    geom.cellside = float(hdr.cellside)
    geom.rotation = float(hdr.rotation)
    geom.nx = g.nx
    geom.ny = g.ny
    top = import_surface(cfg.resolve(cfg.bathymetry_file),
                         cfg.bathymetry_z_factor, not g.origin_given, geom,
                         log)
    if top is None:
        raise InputError(f"unable to import '{cfg.bathymetry_file}'")
    hdr.xorigin = REAL(geom.xorigin)
    hdr.yorigin = REAL(geom.yorigin)
    print(file=log)
    return top


def _start_output(path: str, hdr: _Header, log):
    if path:
        print(f"Result file: '{path}'", file=log)
        parent = os.path.dirname(path)
        if parent and not os.path.isdir(parent):
            try:
                os.makedirs(parent, exist_ok=True)
            except OSError:
                raise InputError('cannot create the folder of the result: '
                                 f'"{parent}"')
        gw.clear_file(path)
    gw.write_string(path, 'TITLE', hdr.title)
    gw.write_vec(path, 'SED_DIAMETERS', hdr.diameters)
    gw.write_float(path, 'CELLSIDE', hdr.cellside)
    gw.write_float(path, 'XORIGIN', hdr.xorigin)
    gw.write_float(path, 'YORIGIN', hdr.yorigin)
    gw.write_float(path, 'ROTATION', hdr.rotation)


def _write_layer(cfg, path, ilayer, time, sealevel, top, columns, sed,
                 maps, kept):
    """Write one initial layer: the basement (ilayer 0) with the
    composition of the columns, later layers with the composition sed"""
    gw.write_string(path, '', '')
    gw.write_float(path, 'TIME', time)
    gw.write_float(path, 'SEALEVEL', sealevel)
    gw.write_grid(path, layer_surface_name(0 if ilayer == 0 else 1, time),
                  top)
    if ilayer == 0:
        columns.write_sed(path, 'SED')
    else:
        for i in range(SedColumn.num_sediments()):
            gw.write_grid(path, f'SED{i + 1}', sed[:, :, i])
    tect = maps.get('TECTONICS')
    if tect is not None and tect.size:
        gw.write_grid(path, 'TECTONICS', tect)
        # FAULT_THROW, FLEX_DEFLECTION, THERMAL_SUBS: as carried on, or zero
        # when this run has the process, so that every layer has them
        on = (any(f.factor != 0 for f in cfg.faults), flexure_on(cfg.flexure),
              thermal_on(cfg.thermal))
        for key, o in zip(KEPT_MAPS, on):
            g = kept.get(key)
            same = g is not None and g.shape == tect.shape
            if same or o:
                gw.write_grid(path, key, g if same else
                              np.zeros(tect.shape, REAL))
    for key in OTHER_MAPS:
        g = maps.get(key)
        if g is not None and g.size:
            gw.write_grid(path, key, g)


def _check_map_sizes(cfg, top, tectonics):
    def bad(what, shape):
        raise InputError(f'{what} has {shape[0]} x {shape[1]} nodes, the '
                         f'surface {top.shape[0]} x {top.shape[1]}')

    if tectonics.size and tectonics.shape != top.shape:
        bad('initial_tectonics', tectonics.shape)
    pm = cfg.organic.productivity_map
    if pm is not None and pm.size and pm.shape != top.shape:
        bad('organic productivity_map', pm.shape)
    for what, groups in (('growth map', cfg.growth),
                         ('dispersion map', cfg.dispersion),
                         ('sheet_flow map', cfg.sheet_flow),
                         ('tectonics map', cfg.tectonics)):
        for g in groups:
            m = g.map
            if m is not None and m.size and m.shape[:2] != top.shape:
                bad(what, m.shape)


def initial_state(cfg: RunConfig, log=sys.stderr) -> ModelState:
    """Build the initial state of a run and write it to the output file.
    Raises InputError."""
    SedColumn.reset_sediments()
    columns = ColumnGrid()
    g = cfg.grid
    hdr = _Header(cfg.title or '', cfg.diameters, g.cellside, g.xorigin,
                  g.yorigin, g.rotation)
    if cfg.continue_from:
        path = cfg.resolve(cfg.continue_from)
        prev = read_result(path)
        layers = prev.layers
        print(f"Continuing from '{cfg.continue_from}': {len(layers)} steps",
              file=log)
        if not hdr.title:
            hdr.title = prev.title
        hdr.diameters = prev.diameters
        geo = prev.geometry
        hdr.cellside = geo.get('CELLSIDE', hdr.cellside)
        hdr.xorigin = geo.get('XORIGIN', hdr.xorigin)
        hdr.yorigin = geo.get('YORIGIN', hdr.yorigin)
        hdr.rotation = geo.get('ROTATION', hdr.rotation)
        # The sea level of the run, if given, holds from the last step on
        if cfg.time.sealevel is not None:
            layers[-1].sealevel = REAL(cfg.time.sealevel)
    else:
        prev = Result()
        if cfg.bathymetry_file:
            top = _import_bathymetry(cfg, hdr, log)
        elif cfg.bathymetry is not None:
            top = np.array(cfg.bathymetry, REAL)
        else:
            top = _empty_grid()
        if cfg.import_notes:
            print('Imported in world coordinates:', file=log)
            for n in cfg.import_notes:
                print(f'  {n}', file=log)
            print(file=log)
        if not top.size:
            raise InputError('the run needs [bathymetry] (or continue_from)')
        t = cfg.time
        base = ResultLayer(time=REAL(t.start if t.start is not None else 0))
        if t.sealevel is not None or not len(t.sealevel_curve):
            base.sealevel = REAL(t.sealevel if t.sealevel is not None else 0)
        else:
            base.sealevel = REAL(t.sealevel_curve[0].imag)
        base.surface = top
        bf = cfg.base_fractions
        if bf is not None and bf.size:
            if bf.ndim == 1:
                base.sed = [np.full((1, 1), x, REAL) for x in bf]
            else:
                base.sed = [np.array(bf[:, :, i], REAL)
                            for i in range(bf.shape[2])]
        if cfg.initial_tectonics is not None and cfg.initial_tectonics.size:
            base.maps['TECTONICS'] = np.array(cfg.initial_tectonics, REAL)
        layers = [base]
    diameters = hdr.diameters
    copy_diameters = None
    if diameters is not None and not len(diameters):
        diameters = None

    output = cfg.resolve(cfg.output)
    sed = np.zeros((0, 0, 0), REAL)  # fractions, one slice per sediment
    kept = {}
    prevtop = None
    surfaces_written = []
    cs = float(hdr.cellside)
    for il, layer in enumerate(layers):
        top = np.array(layer.surface, REAL)
        # Fractions given with this layer
        if layer.sed:
            nx = ny = 1
            for s in layer.sed:
                if s is not None and s.size > 1:
                    nx, ny = s.shape
            if sed.shape[0] != nx or sed.shape[1] != ny or \
                    sed.shape[2] < len(layer.sed):
                sed = gd.resize(sed, (nx, ny, max(sed.shape[2],
                                                  len(layer.sed))))
            for i, s in enumerate(layer.sed):
                if s is None or not s.size:
                    continue
                if s.size == 1:
                    sed[:, :, i] = s.flat[0]
                elif s.shape == (nx, ny):
                    sed[:, :, i] = s
                else:
                    raise InputError('the maps of base_fractions differ in '
                                     'size')
        # Surfaces lowered by the compaction since they were written, and
        # the composition taken from where the faults have moved it
        sh = prev.shift
        if il < sh.shape[2] and sh.shape[:2] == top.shape:
            top = (top - sh[:, :, il]).astype(REAL)
        ox, oy = prev.dx, prev.dy
        if il < ox.shape[2] and il < oy.shape[2] and \
                ox.shape[:2] == sed.shape[:2] and \
                oy.shape[:2] == sed.shape[:2] and cs > 0:
            old = sed.copy()
            nr, nc = old.shape[:2]
            for iy in range(nc):
                for ix in range(nr):
                    sx = ix - int(math.floor(float(ox[ix, iy, il]) / cs +
                                             0.5))
                    sy = iy - int(math.floor(float(oy[ix, iy, il]) / cs +
                                             0.5))
                    sx = min(max(sx, 0), nr - 1)
                    sy = min(max(sy, 0), nc - 1)
                    sed[ix, iy, :] = old[sx, sy, :]
        if il == 0:
            numsed = sed.shape[2]
            if numsed == 0:
                numsed = len(diameters) if diameters is not None else 0
            if numsed == 0:
                print('WARNING: no base sediment fractions or diameters '
                      'given; using 3 sediments in equal parts', file=log)
                numsed = 3
            print(f'Sediments: {numsed}', file=log)
            # Provenance: numsed classes, each as one copy per source
            ngroup = 1
            if cfg.provenance.on:
                setup_provenance(cfg, numsed, log)
                ngroup = len(cfg.provenance.sources)
                SedColumn.set_group_size(ngroup)
                if sed.shape[2] > 0:  # The basement into its own copy
                    full = np.zeros(sed.shape[:2] + (numsed * ngroup,), REAL)
                    for i in range(min(numsed, sed.shape[2])):
                        full[:, :, i * ngroup] = sed[:, :, i]
                    sed = full
            SedColumn.set_num_sediments(numsed * ngroup)
            nx, ny = top.shape
            if sed.shape[0] <= 1 and sed.shape[1] <= 1:
                fracs = np.zeros(numsed * ngroup, REAL)
                for i in range(numsed):
                    fracs[i * ngroup] = sed[0, 0, i * ngroup] if sed.size \
                        else REAL(1.0) / REAL(numsed)
                columns.create_basement(nx, ny, fracs)
            else:
                if sed.shape[:2] != top.shape:
                    raise InputError(
                        f'the maps of base_fractions have {sed.shape[0]} x '
                        f'{sed.shape[1]} nodes, the surface {nx} x {ny}')
                columns.create_basement_map(nx, ny, sed)
            if diameters is not None:
                if len(diameters) < numsed:
                    raise InputError(f'{len(diameters)} sediment diameters '
                                     f'for {numsed} sediments')
            else:
                diam = REAL(10.0 ** (numsed // 2 - 1))
                d = np.zeros(numsed, REAL)
                for i in range(numsed):
                    d[i] = diam
                    diam = REAL(diam / REAL(10.0))
                print('WARNING: no sediment diameters given; using (mm): ' +
                      ' '.join(format_g(x) for x in d), file=log)
                diameters = d
            hdr.diameters = diameters
            if ngroup > 1:
                SedColumn.set_sed_trans_from_diam(np.array(
                    [diameters[i // ngroup] for i in range(numsed * ngroup)],
                    REAL))
            else:
                SedColumn.set_sed_trans_from_diam(diameters)
            _start_output(output, hdr, log)
            if cfg.provenance.on:
                copy_diameters = expand_provenance(cfg, diameters)
        else:
            if sed.shape[2] < SedColumn.num_sediments() or \
                    sed.shape[:2] != top.shape:
                raise InputError(f"step {il} of '{cfg.continue_from}' lacks "
                                 'sediment fractions')
            columns.add_layer_from_tops(prevtop, top, sed)
        if il + 1 < len(layers) and layers[il + 1].time < layer.time:
            print(f'WARNING: the time goes back from {format_g(layer.time)} '
                  f'to {format_g(layers[il + 1].time)}', file=log)
        for key in KEPT_MAPS:
            if key in layer.maps:
                kept[key] = layer.maps[key]
        prevtop = top
        surfaces_written.append(top.copy())
        _write_layer(cfg, output, il, layer.time, layer.sealevel, top,
                     columns, sed, layer.maps, kept)
    nlayers = len(layers)
    print(f'Initial layers, the basement included: {nlayers}', file=log)

    last = layers[-1]
    top = prevtop.copy()
    tectonics = last.maps.get('TECTONICS', _empty_grid()).copy()
    _check_map_sizes(cfg, top, tectonics)
    state = ModelState(
        columns=columns, top=top, cellside=REAL(hdr.cellside),
        time=REAL(last.time), sealevel_curve=cfg.time.sealevel_curve,
        output=output, numlayers=nlayers, diameters=hdr.diameters
        if copy_diameters is None else copy_diameters,
        xorigin=REAL(hdr.xorigin), yorigin=REAL(hdr.yorigin),
        rotation=REAL(hdr.rotation),
        tectonics=tectonics,
        carried=frozenset(k for k, v in last.maps.items() if v.size),
        carried_fault_throw=kept.get('FAULT_THROW'),
        carried_flexure=kept.get('FLEX_DEFLECTION'),
        carried_thermal=kept.get('THERMAL_SUBS'),
        carried_salt_thickness=last.maps.get('SALT_THICKNESS'),
        carried_salt_roof=last.maps.get('SALT_ROOF'),
        surfaces_written=surfaces_written)
    if state.tectonics.size:
        state.top += state.tectonics
    return state
