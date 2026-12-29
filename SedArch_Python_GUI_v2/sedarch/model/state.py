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

The state is the sediment layers (core/strata.py), the surface (`top`), the
tectonics and the maps the processes share (wave energy, wave currents, sheet
flow, turbidity). The initial state is built from the run settings: from the
bathymetry and basement fractions of a new run, or from the layers of an
earlier result (`continue_from`), whose last maps are carried on. The
output file starts with a header and the layers of the initial state.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from ..config import RunConfig
from ..core.curves import Curve
from ..core.strata import Strata
from ..errors import InputError
from ..io.records import BLANK_LINE, Record, RecordWriter
from ..io.surface_import import GridGeometry, import_surface
from ..io.surface_names import layer_surface_name
from ..numerics import REAL
from .provenance import write_deposit
from ..processes.isostasy import flexure_on, thermal_on

KEPT_MAPS = ('FAULT_THROW', 'FLEX_DEFLECTION', 'THERMAL_SUBS')
OTHER_MAPS = ('WAVE_ERG_MAP', 'WAVE_ERGVX_MAP', 'WAVE_ERGVY_MAP',
              'WAVE_CUR_VX_MAP', 'WAVE_CUR_VY_MAP', 'SFLOW_DISCHARGE_MAP',
              'SFLOW_DEPTH_MAP', 'TURBIDITY_MAP', 'SALT_THICKNESS',
              'SALT_ROOF', 'FAULT_BURIED')


def _empty_grid():
    return np.zeros((0, 0), REAL)


@dataclass
class ModelState:
    def __setstate__(self, state):
        # Checkpoints from before bed_speed_curve do not have it
        self.__dict__.update({'wave_bed_speed': _empty_grid()}, **state)

    strata: Strata                  # sediment layers and basement
    top: np.ndarray                 # surface (m), (nx, ny)
    cellside: REAL
    time: REAL                      # ka
    sealevel_curve: Curve
    writer: RecordWriter            # of the result file
    numlayers: int                  # layers of the initial state
    diameters: np.ndarray           # mm, one for each sediment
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
    # largest orbital speed of the waves at the bed (m/s), for growth
    wave_bed_speed: np.ndarray = field(default_factory=_empty_grid)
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
    # continue_from: ka the earlier run covered, and the FACIES map of each
    # of its layers (None: it had none)
    elapsed_before: float = 0.0
    facies_before: list | None = None
    # names of the maps of the last step of the result continued from
    carried: frozenset = frozenset()
    carried_fault_throw: np.ndarray | None = None
    carried_fault_buried: np.ndarray | None = None
    carried_flexure: np.ndarray | None = None
    carried_thermal: np.ndarray | None = None
    carried_salt_thickness: np.ndarray | None = None
    carried_salt_roof: np.ndarray | None = None
    # the surfaces of the initial state, as written
    surfaces_written: list = field(default_factory=list)
    # continue_from: HORIZON_SHIFT, HORIZON_DX, HORIZON_DY of the earlier
    # result (None: a new run)
    horizons_before: tuple | None = None
    # record of the explicit schemes (model/stability.py; None: none)
    stability: object = None
    # mobility of each sediment (core/exchange.py), for the processes that
    # exchange sediment with a flow (None: no such process)
    mobility: np.ndarray | None = None
    # names of the records of the starting layer (the last layer written
    # before the run), for the first layer of the run, which adds the maps
    # the starting layer lacks (model/simulation.py _fill_start)
    start_keys: frozenset | None = None
    # with continue_from: the maps of that layer in the earlier result
    start_maps: dict | None = None

    @property
    def output(self) -> str:
        """The result file ("" = standard output)"""
        return self.writer.path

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


class _Names:
    """Writes records to a file and notes their names"""

    def __init__(self, file):
        self.file = file
        self.keys = []

    def write(self, record):
        self.keys.append(record.keyword)
        self.file.write(record)


def _write_layer(cfg, out, ilayer, time, sealevel, top, strata, sed,
                 maps, kept):
    """Write one initial layer: the basement (ilayer 0) with the
    fractions of strata, later layers with the fractions sed. Gives the
    names of the records written"""
    file = out
    out = _Names(file)
    file.write(BLANK_LINE)
    out.write(Record('TIME', time))
    out.write(Record('SEALEVEL', sealevel))
    out.write(Record(layer_surface_name(0 if ilayer == 0 else 1, time), top))
    if ilayer == 0:
        write_deposit(out, strata)
    else:
        for i in range(strata.nsed):
            out.write(Record(f'SED{i + 1}', sed[:, :, i]))
    tect = maps.get('TECTONICS')
    if tect is not None and tect.size:
        out.write(Record('TECTONICS', tect))
        # FAULT_THROW, FLEX_DEFLECTION, THERMAL_SUBS: as carried on, or zero
        # when this run has the process, so that every layer has them
        on = (any(f.factor != 0 for f in cfg.faults), flexure_on(cfg.flexure),
              thermal_on(cfg.thermal))
        for key, o in zip(KEPT_MAPS, on):
            g = kept.get(key)
            same = g is not None and g.shape == tect.shape
            if same or o:
                out.write(Record(key, g if same else
                                 np.zeros(tect.shape, REAL)))
    for key in OTHER_MAPS:
        g = maps.get(key)
        if g is not None and g.size:
            out.write(Record(key, g))
    g = maps.get('FACIES')  # for the net-to-gross of a continued run
    if cfg.facies and g is not None and g.size:
        out.write(Record('FACIES', g))
    return frozenset(out.keys)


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


def _known(sed, strata):
    """The fractions of a layer of an earlier result; nodes where they are
    all 0 get those of the sediment now at the top"""
    f = sed[:, :, :strata.nsed].astype(np.float64)
    none = f.sum(axis=2) == 0
    if none.any():
        f[none] = strata.top_fractions()[none]
    return f


__all__ = ['KEPT_MAPS', 'ModelState', 'OTHER_MAPS']
