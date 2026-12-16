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
"""One SedArch run: read the run file, build the initial state, run the time
steps and write the result.

Each time step adds a layer on top of every sediment column and runs the
transport processes (model/processes.py): channel refill, waves, wave
currents, dispersion, channel flow, sheet flow, tides, hillslope, stream
power, growth, pelagic rain, slope failure, karst, cementation, organic
matter; bedrock units set the rock at the top of each column first. The
structure (model/structure.py: tectonics, faults, salt, thermal subsidence,
flexure) moves once at the end of the step, or, with [structure] order
"start" or several sub-steps, at the start or the end of each sub-step.
Compaction follows. Each step writes TIME, SEALEVEL, SURFACE_<time>, SED,
the maps of the processes, TECTONICS and the structure maps; the run ends
with the horizon volumes (model/horizons.py) and, with [backstrip] or
[cementation], the backstripping and cemented-fraction volumes.
"""

from __future__ import annotations

import math
import os
import subprocess
import sys
from dataclasses import dataclass

import numpy as np

from ..config import RunConfig, read_run, run_fingerprint
from ..core.grid_ops import interpolate_value
from ..errors import InputError
from ..io import grid_writer as gw
from ..io.numbers import format_g
from ..io.surface_names import surface_name
from ..numerics import REAL, HUGE
from ..core.sediment_column import SedColumn
from ..processes.backstrip import backstrip_columns
from ..processes.base import StepTime
from ..processes.bedrock import BedrockUnits, bedrock_units_on
from ..processes.cementation import cemented_fractions, cementation_on
from ..processes.compaction import compaction_on
from .horizons import Horizons, move_with_columns
from .measures import (compute_measures, measure_text, measures_path,
                       read_measure_file, write_measures)
from .provenance import (expand_measures, source_fraction, source_keyword,
                         source_volumes)
from .processes import landform_on, make_transport, stream_power_on
from .state import ModelState, initial_state
from .structure import Structure
from .facies import Facies, facies_on
from ..paleoEnvironment.classes import EnvClasses
from .stability import Stability
from .sequence import Sequence, _rows_up_to
from ..io.result_export import (ExportError, ExportOptions, export_result,
                                read_result_steps)
from . import checkpoint as ckpt
from ..processes import channel_paths
from .synthetic import setup_synthetic, write_synthetics

# Environment variable: when set, relative paths of a run file start from
# the folder of the run file instead of the current folder
RUN_RELATIVE = 'SEDARCH_RUN_RELATIVE'


def run_folder(infile: str) -> str:
    """The folder relative paths of a run file start from ("" = current)"""
    if os.environ.get(RUN_RELATIVE):
        return os.path.realpath(os.path.dirname(infile) or '.')
    return ''


def layer_counts(columns) -> np.ndarray:
    """Number of layers of each column (the basement included)"""
    n = np.zeros((columns.nx, columns.ny), REAL)
    for iy in range(columns.ny):
        for ix in range(columns.nx):
            n[ix, iy] = REAL(len(columns(ix, iy).layers))
    return n


@dataclass
class Budget:
    name: str
    raised: float = 0.0   # m3
    lowered: float = 0.0  # m3
    used: bool = False
    # [budget]: change of the volume of each grain class in the grid (m3),
    # summed over the run and over the step under way
    change: list = None
    step: list = None
    in_step: bool = False


def class_inventory(columns, cellside) -> list:
    """[budget]: volume of each grain class in the layers above the basement
    (m3), summed in double precision node by node (iy, then ix) and layer by
    layer up, as the C++ engine sums it"""
    nsed = SedColumn.nsed
    g = SedColumn.group_size()
    layers = [x for c in columns.cols for x in c.layers[1:]]
    if layers:
        a = np.concatenate(layers).astype(np.float64).reshape(-1, nsed)
        # accumulate (not sum) keeps the sums in order
        typ = np.add.accumulate(a, axis=0)[-1].tolist()
    else:
        typ = [0.0] * nsed
    area = float(cellside) * float(cellside)
    cls = [0.0] * SedColumn.num_classes()
    for is_ in range(nsed):
        cls[is_ // g] += typ[is_] * area
    return cls


class Simulation:
    def __init__(self, infile, err=sys.stderr, step_callback=None,
                 settings=(), measure_file='', restart=''):
        """step_callback(step, total, time, top, sealevel) is called after
        each step is written (top is a copy, (nx, ny)); returning True
        stops the run. settings: changes of the run file as read
        ("key=value", see config.apply_setting); measure_file: a file of
        [[measure]] tables, whose values at the end of the run are written
        to measures.csv in the folder of the result; restart: a checkpoint
        file to continue the run from (model/checkpoint.py)."""
        self.infile = infile
        self.restart = restart
        self.fingerprint = 0
        self.outfile = ''  # the result file (checkpoints, restart)
        self.last_checkpoint = ''
        self.output_text = ''  # output as the run file gives it
        self.settings = list(settings)
        self.measure_file = measure_file
        self.measures = []
        self.err = err
        self.step_callback = step_callback
        self.cancelled = False
        self.ok = True
        self.cfg: RunConfig | None = None
        self.state: ModelState | None = None
        self.transport = []
        self.structure = Structure()
        self.horizons = Horizons()
        self.compaction = False
        self.nsteps = 0
        self.budget: list[Budget] = []
        self.transport_row = []
        self.compaction_row = self.structure_row = self.lateral_row = 0
        self.top_before = None
        self.step_change = np.zeros((0, 0), REAL)  # transport change
        self.exhumation = np.zeros((0, 0), REAL)  # eroded since the start
        self.last_top = None
        self.sealevel_last = REAL(0)
        self.timelast = REAL(-HUGE)
        # [backstrip]: water depth and sea level at the start and at the end
        # of each step; layers of the columns (also for [cementation])
        self.bs_water = []
        self.bs_sea = []
        self.bs_layers = []
        self.layer_times = []  # time of each bs_layers entry (ka)
        self.layer_counts = False
        self.bedrock = False
        self.bedrock_units = BedrockUnits()
        self.facies = Facies()
        self.env_classes = EnvClasses()
        # [budget]: volume of each grain class after the last process and at
        # the start of the run (m3); the file of the rows of every step
        self.inventory = []
        self.inventory_start = []
        self.budget_csv = None
        self.sequence = Sequence()


    @property
    def output(self) -> str:
        """The result file ("" = standard output, or not started)"""
        return self.state.output if self.state is not None else ''

    def say(self, *text):
        print(*text, sep='', file=self.err)

    def run(self) -> bool:
        """Run all steps; False if the run file or initial state is wrong
        (self.ok is False if a step failed)"""
        try:
            self.setup()
        except InputError as e:
            self.say(f'ERROR: {e}')
            self.ok = False
            return False
        state = self.state
        first = 0
        if self.restart:
            first = self.restart_run()
            if first is None:
                self.ok = False
                return False
            state = self.state
        if self.cfg.budget_file and not self.open_budget_file(first):
            self.ok = False
            return False
        if not self.sequence.open_file(first, self.err):
            self.ok = False
            return False
        self.say('\nRunning...')
        stab = state.stability
        for istep in range(first, self.nsteps):
            stab.step = istep
            if not self.step(istep):
                self.ok = False
                break
            if stab.must_stop:
                self.say(f'\nERROR: {stab.stop_message}')
                self.ok = False
                break
            if self.checkpoint_due(istep + 1) and \
                    not self.write_checkpoint_file(istep + 1):
                self.ok = False
                break
            if self.step_callback is not None and self.step_callback(
                    istep + 1, self.nsteps, float(state.time), self.last_top,
                    float(self.sealevel_last)):
                self.cancelled = True
                self.say('\nRun cancelled')
                break
        self.horizons.write(state.output)
        cfg = self.cfg
        if cfg.backstrip.on and self.ok:
            thick, subs = backstrip_columns(
                state.columns, self.bs_layers, cfg.compaction, cfg.backstrip,
                self.bs_water, self.bs_sea)
            gw.write_volume(state.output, 'BACKSTRIP_THICKNESS', thick)
            gw.write_volume(state.output, 'BACKSTRIP_SUBSIDENCE', subs)
        if cementation_on(cfg.cementation) and self.ok:
            frac = cemented_fractions(state.columns, self.bs_layers,
                                      cfg.cementation)
            gw.write_volume(state.output, 'CEMENT_FRACTION', frac)
        self.say()
        self.report_budget()
        state.stability.report(self.say)
        if cfg.provenance.on:
            self.report_provenance()
        if self.env_classes.on and self.ok:
            self.env_classes.report(state.columns, state.cellside, self.say)
        if facies_on(cfg.facies) and self.ok:
            self.facies.finish(state.columns, state.top, self.bs_layers,
                               state.cellside, state.output, self.say)
        if self.measures:
            self.write_measure_file()
        if cfg.synthetic.on and self.ok:
            self.write_synthetic_files()
        if self.ok and state.output:
            for p in self.transport:
                w = getattr(p, 'write_files', None)
                if w is not None and not w(os.path.dirname(state.output)):
                    self.ok = False
        self.export_result()
        self.postprocess()
        return True

    def write_measure_file(self):
        state = self.state
        path = measures_path(state.output)
        sea = interpolate_value(self.cfg.time.sealevel_curve, self.timelast)
        v = compute_measures(self.measures, state.columns, state.top,
                             state.cellside, sea)
        if not write_measures(path, self.measures, v):
            self.say(f"ERROR: cannot write '{path}'")
            return
        self.say(f'\nMeasures ({path}):')
        for m, x in zip(self.measures, v):
            self.say(f'  {m.name:<24} {measure_text(x)}')

    def write_synthetic_files(self):
        sy = self.cfg.synthetic
        if not sy.seismic and not sy.wells:
            return
        state = self.state
        if not state.output:
            self.say('WARNING: [synthetic] needs a result file (its folder '
                     'holds the SEG-Y and LAS files); nothing written')
            return
        sea = interpolate_value(self.cfg.time.sealevel_curve, self.timelast)
        write_synthetics(sy, state.columns, state.top, sea, state.cellside,
                         state.xorigin, state.yorigin, state.rotation,
                         self.bs_layers, self.layer_times,
                         os.path.dirname(state.output), self.err,
                         self.cfg.provenance.sources
                         if self.cfg.provenance.on else [],
                         self.facies if facies_on(self.cfg.facies) else None,
                         self.env_classes if self.env_classes.on else None)

    def report_provenance(self):
        v = source_volumes(self.state.columns)
        cs = float(self.state.cellside)
        area = cs * cs
        total = 0.0
        for x in v:
            total += x
        self.say('\nProvenance of the deposit (km3, part):')
        for name, x in zip(self.cfg.provenance.sources, v):
            part = x / total if total > 0 else 0.0
            self.say(f'  {name:<24} {x * area * 1e-9:.4f}  {part:.3f}')

    # Set up

    def setup(self):
        """Read the run file, build the initial state and the processes.
        Raises InputError."""
        infile = self.infile
        if not os.path.isfile(infile):
            raise InputError(f"run file '{infile}' not found (paths start "
                             f"from '{os.getcwd()}')")
        if not infile.lower().endswith('.toml'):
            raise InputError(f"run file '{infile}' is not a .toml file "
                             '(see FILE_FORMATS.md)')
        folder = run_folder(infile)
        self.say(f"Relative paths are taken from '{folder or os.getcwd()}'")
        self.cfg = cfg = read_run(infile, folder, self.settings)
        for setting in self.settings:
            self.say(f'Setting: {setting}')
        if self.restart or cfg.checkpoint.on():
            if not cfg.output:
                raise InputError('checkpoints and restarts need a result '
                                 'file')
            self.fingerprint = run_fingerprint(infile, self.settings)
            self.outfile = cfg.resolve(cfg.output)
            self.output_text = cfg.output
        if self.restart:  # The set-up is written apart, then compared
            stem, ext = os.path.splitext(os.path.basename(self.outfile))
            cfg.output = os.path.join(os.path.dirname(self.outfile),
                                      stem + '.restart' + ext)
        if self.measure_file:
            self.measures = read_measure_file(self.measure_file)
        self.state = state = initial_state(cfg, self.err)
        state.stability = Stability(cfg.stability)
        if cfg.provenance.on:
            expand_measures(cfg.provenance, self.measures)
        else:
            for m in self.measures:
                if m.sources:
                    raise InputError(f"measure '{m.name}': sources need a "
                                     '[provenance] table in the run file')
        self.timelast = REAL(state.time)
        g = format_g
        nx, ny = state.top.shape
        t = cfg.time
        self.nsteps = int(REAL(t.step_count) + REAL(0.5))
        cs = state.cellside
        self.say(f'Grid: {nx} x {ny} nodes (west-east x south-north), cell '
                 f'side {g(cs)} m, {g(REAL(nx - 1) * cs)} m x '
                 f'{g(REAL(ny - 1) * cs)} m')
        self.say(f'Time: {self.nsteps} step(s) of {g(t.step_duration)} ka '
                 f'from {g(state.time)} ka to '
                 f'{g(REAL(self.nsteps) * REAL(t.step_duration) + state.time)}'
                 ' ka')
        self.say(f'Sea level: {len(state.sealevel_curve)} curve point(s)')
        self.transport = make_transport(cfg, state, self.err)
        comp = cfg.compaction
        self.compaction = compaction_on(comp.porosity)
        if self.compaction:
            nsed = SedColumn.num_sediments()
            phi, c = comp.porosity, comp.decay
            if len(phi) != nsed or len(c) != nsed:
                raise InputError('[compaction] needs one porosity and one '
                                 f'decay length per sediment ({nsed})')
            for i in range(nsed):
                if phi[i] < 0 or phi[i] >= 1 or c[i] <= 0:
                    raise InputError(
                        f'[compaction] of sediment {i + 1}: porosity must be '
                        '0 or more and below 1, decay length above 0')
        b = cfg.backstrip
        if b.on:
            nsed = SedColumn.num_sediments()
            if not self.compaction:
                raise InputError('[backstrip] needs [compaction] (the '
                                 'porosity law of the deposits)')
            gd = np.asarray(b.grain_density, REAL)
            if not len(gd):
                gd = np.full(nsed, REAL(2650.0), REAL)
            elif len(gd) == 1 and nsed > 1:
                gd = np.full(nsed, gd[0], REAL)
            b.grain_density = gd
            if len(gd) != nsed:
                raise InputError('[backstrip] grain_density needs one value, '
                                 f'or one per sediment ({nsed})')
            rw, rm = REAL(b.water_density), REAL(b.mantle_density)
            if not rw > 0 or not rm > rw or not all(x > rw for x in gd):
                raise InputError('[backstrip] densities: water above 0, '
                                 'grains and mantle above water')
            sea0 = REAL(interpolate_value(state.sealevel_curve, state.time))
            self.bs_sea = [sea0]
            self.bs_water = [(sea0 - state.top).astype(REAL)]
        if cfg.synthetic.on:
            setup_synthetic(cfg.synthetic,
                            comp.porosity if self.compaction else [],
                            comp.decay if self.compaction else [], self.err)
        if facies_on(cfg.facies):
            self.facies.setup(cfg.facies, state.columns)
        self.env_classes.setup(cfg, state.columns, state.diameters)
        if not self.env_classes.on and any(f.environments
                                           for f in cfg.facies):
            raise InputError('[[facies]] environments needs '
                             '[paleoEnvironment.classes]')
        self.layer_counts = b.on or cementation_on(cfg.cementation) or \
            cfg.synthetic.on or facies_on(cfg.facies)
        if self.layer_counts:
            self.bs_layers = [layer_counts(state.columns)]
            self.layer_times = [REAL(state.time)]
        self.bedrock = bedrock_units_on(cfg.bedrock)
        if self.bedrock:
            self.bedrock_units.setup(cfg.bedrock, state.columns)
        self.structure.setup(cfg, state, state.numlayers > 1, self.err)
        self.horizons.start(state.surfaces_written, self.compaction,
                            self.structure.lateral(),
                            self.structure.fold_layers(), state.top)
        for p in self.transport:
            p.describe()
        if self.compaction:
            self.say('Compaction: porosity ' +
                     ' '.join(g(x) for x in comp.porosity) +
                     ', decay length (m) ' +
                     ' '.join(g(x) for x in comp.decay))
        if self.bedrock:
            self.say(f'Bedrock units: {len(cfg.bedrock)}')
            for u, unit in enumerate(cfg.bedrock):
                m = unit.base_map
                base = f'map ({g(REAL(m.min()))} to {g(REAL(m.max()))} m)' \
                    if m is not None else f'{g(REAL(unit.base))} m'
                line = f'  unit {u + 1}: base {base}, erodibility x ' \
                    f'{g(REAL(unit.erodibility))}'
                if len(unit.fractions):
                    line += ', fractions ' + ' '.join(
                        g(REAL(f)) for f in unit.fractions)
                self.say(line)
            if not (stream_power_on(cfg.stream_power) or
                    landform_on(cfg.landform)):
                self.say('WARNING: bedrock units without [stream_power] or '
                         '[landformDynamics]: only their fractions are used')
        if facies_on(cfg.facies):
            self.facies.describe(self.say)
        if self.env_classes.on:
            self.env_classes.describe(self.say)
        q = cfg.sequence
        self.sequence.setup(
            q, cfg.resolve(q.file), state.cellside,
            {'section': cfg.resolve(q.section_file),
             'point': cfg.resolve(q.point_file),
             'wheeler': cfg.resolve(q.wheeler_file)}, state.top.shape)
        self.sequence.describe(self.say)
        state.stability.describe(self.say)
        if cfg.synthetic.on:
            sy = cfg.synthetic
            line = (f'Synthetics after the run: Ricker {g(sy.frequency)} Hz, '
                    f'{g(sy.sample_interval)} ms; matrix velocity ' +
                    ' '.join(g(x) for x in sy.matrix_velocity) +
                    ' m/s, porosity ' + ' '.join(g(x) for x in sy.porosity))
            if len(sy.decay):
                line += ', decay length (m) ' + ' '.join(
                    g(x) for x in sy.decay)
            self.say(line + f'; {len(sy.seismic)} section(s), '
                     f'{len(sy.wells)} well(s)')
        if b.on:
            self.say('Backstripping after the run: grain density ' +
                     ' '.join(g(x) for x in b.grain_density) +
                     f', mantle {g(REAL(b.mantle_density))}, water '
                     f'{g(REAL(b.water_density))} kg/m3')
        names = []
        for p in self.transport:
            n = len(self.budget)
            self.transport_row.append(self.budget_row(p.name))
            if len(self.budget) > n:
                names.append(p.name)
        if self.compaction:
            self.compaction_row = self.budget_row('compaction')
            names.append('compaction')
        names.extend(self.structure.parts())
        self.structure_row = self.budget_row('tectonics, faults')
        self.lateral_row = self.budget_row('lateral motion')
        if cfg.budget_file:
            for b in self.budget:
                b.change = [0.0] * SedColumn.num_classes()
                b.step = [0.0] * SedColumn.num_classes()
            self.inventory = class_inventory(state.columns, state.cellside)
            self.inventory_start = list(self.inventory)
        self.say('Processes:' + (' ' + ', '.join(names) if names else
                                 ' none'))

    def budget_row(self, name) -> int:
        for i, b in enumerate(self.budget):
            if b.name == name:
                return i
        self.budget.append(Budget(name))
        return len(self.budget) - 1

    # Checkpoints and restarts

    # The objects of a run that change in the time steps
    _SAVED = ('cfg', 'state', 'transport', 'structure', 'horizons', 'budget',
              'top_before', 'step_change', 'exhumation', 'last_top',
              'sealevel_last', 'timelast', 'bs_water', 'bs_sea', 'bs_layers',
              'layer_times', 'bedrock_units', 'facies', 'env_classes',
              'inventory',
              'inventory_start', 'sequence')

    def _streams(self):
        return {'err': self.err, 'stderr': sys.stderr, 'stdout': sys.stdout}

    def save_state(self) -> bytes:
        objects = {k: getattr(self, k) for k in self._SAVED}
        objects['sediments'] = (SedColumn.nsed, SedColumn.ngroup,
                                SedColumn.trans_, SedColumn.iord_)
        objects['channel_shifts'] = channel_paths._shift_icall
        return ckpt.dump_state(objects, self._streams())

    def load_state(self, data: bytes):
        """Raises CheckpointError"""
        objects = ckpt.load_state(data, self._streams())
        keys = set(self._SAVED) | {'sediments', 'channel_shifts'}
        if not isinstance(objects, dict) or set(objects) != keys:
            raise ckpt.CheckpointError('the checkpoint does not hold the '
                                       'state of a run')
        nsed, ngroup, trans, iord = objects['sediments']
        if nsed != SedColumn.nsed or ngroup != SedColumn.ngroup:
            raise ckpt.CheckpointError('the checkpoint has another number of '
                                       'sediments')
        new = self.cfg
        for k in self._SAVED:
            setattr(self, k, objects[k])
        SedColumn.trans_ = trans
        SedColumn.iord_ = iord
        channel_paths._shift_icall = objects['channel_shifts']
        # What a restart may change
        cfg = self.cfg
        cfg.path, cfg.folder = new.path, new.folder
        cfg.time.step_count = new.time.step_count
        cfg.checkpoint = new.checkpoint
        cfg.output = self.output_text
        self.state.output = self.outfile

    def restart_run(self):
        """Load the checkpoint self.restart and cut the result file back to
        it; the number of steps done, or None (with a message)"""
        tmp = self.state.output  # The set-up of this run, written apart
        out = self.outfile
        where = self.restart

        def fail(msg):
            try:
                os.remove(tmp)
            except OSError:
                pass
            self.say(f"ERROR: restart from '{where}': {msg}")
            return None

        try:
            h, data = ckpt.read_checkpoint(where)
        except ckpt.CheckpointError as e:
            return fail(str(e))
        if h.fingerprint != self.fingerprint:
            return fail('the run file (or a --set value) is not the one that '
                        'wrote the checkpoint; only [time] step_count, '
                        '[checkpoint] and output may change')
        if h.step > self.nsteps:
            return fail(f'the checkpoint is after step {h.step}; the run has '
                        f'{self.nsteps} steps')
        # The result must start with the set-up of this run and hold what
        # the checkpoint saw
        try:
            nset = os.path.getsize(tmp)
        except OSError:
            nset = -1
        a = ckpt.hash_file(tmp, nset) if nset >= 0 else None
        if a is None:
            return fail(f"cannot read the set-up written to '{tmp}'")
        try:
            nres = os.path.getsize(out)
        except OSError:
            return fail(f"the result file '{out}' is not there")
        if nres < h.result_size or \
                ckpt.hash_file(out, h.result_size) != h.result_hash:
            return fail(f"the result file '{out}' is not the one written up "
                        'to the checkpoint')
        if ckpt.hash_file(out, nset) != a:
            return fail(f"the result file '{out}' does not start with the "
                        'initial state of this run (has a file the run reads '
                        'changed?)')
        try:
            self.load_state(data)
        except ckpt.CheckpointError as e:
            return fail(str(e))
        try:
            os.remove(tmp)
        except OSError:
            pass
        try:
            os.truncate(out, h.result_size)
        except OSError as e:
            self.say(f"ERROR: cannot cut '{out}' back to the checkpoint: "
                     f'{e.strerror}')
            return None
        self.say(f"Restart from '{where}': after step {h.step} "
                 f'({format_g(REAL(h.time))} ka); the result file is cut '
                 'back to it')
        return h.step

    def checkpoint_due(self, done) -> bool:
        c = self.cfg.checkpoint
        if not c.on():
            return False
        if c.every > 0 and done % c.every == 0:
            return True
        half = REAL(REAL(0.5) * REAL(self.cfg.time.step_duration))
        t0 = self.state.time
        for t in c.times:
            if REAL(t0 - half) < t <= REAL(t0 + half):
                return True
        return False

    def write_checkpoint_file(self, done) -> bool:
        s = self.state
        out = self.outfile
        try:
            size = os.path.getsize(out)
        except OSError:
            size = -1
        rhash = ckpt.hash_file(out, size) if size >= 0 else None
        if rhash is None:
            self.say(f"\nERROR: cannot read the result file '{out}' for the "
                     'checkpoint')
            return False
        data = self.save_state()
        stem = os.path.splitext(os.path.basename(out))[0]
        path = os.path.join(os.path.dirname(out), f'{stem}_{done}.ckpt')
        h = ckpt.CheckpointHeader(self.fingerprint, done, float(s.time), size,
                                  rhash)
        try:
            ckpt.write_checkpoint(path, h, data)
        except ckpt.CheckpointError as e:
            self.say(f'\nERROR: {e}')
            return False
        self.say(f'\n  checkpoint after step {done} ({format_g(s.time)} ka): '
                 f"'{path}' ({len(data) / 1048576.0:.3g} MB)")
        if not self.cfg.checkpoint.keep_all and self.last_checkpoint and \
                self.last_checkpoint != path:
            try:
                os.remove(self.last_checkpoint)
            except OSError:
                pass
        self.last_checkpoint = path
        return True

    # Time step

    def step(self, istep) -> bool:
        s = self.state
        dur = REAL(self.cfg.time.step_duration)
        print(f'  step {istep + 1} of {self.nsteps}, time {format_g(s.time)} '
              f'to {format_g(REAL(s.time + dur))} ka', end='\r',
              file=self.err)
        t = StepTime(istep, s.time, dur, REAL(s.time + dur))
        sealevel_end = interpolate_value(self.cfg.time.sealevel_curve, t.end)
        if self.sequence.on():
            self.sequence.begin_step(
                s.top, s.tectonics, s.columns,
                interpolate_value(self.cfg.time.sealevel_curve, t.begin),
                t.begin)
        s.columns.add_empty_layer()
        self.top_before = s.top.copy()
        self.horizons.begin_step(s.top)
        st = self.structure
        st.begin_step()
        if self.cfg.map_erosion:
            self.step_change = np.zeros(s.top.shape, REAL)
            if not self.exhumation.size:  # first step: initial state
                self.exhumation = np.zeros(s.top.shape, REAL)
                gw.write_grid(s.output, 'EROSION', self.exhumation)
                gw.write_grid(s.output, 'EXHUMATION', self.exhumation)
        tect = st.on()
        if not st.split():
            if not self.run_transport(t):
                return False
        else:
            n = st.substeps()
            for k in range(n):
                tb = REAL(t.begin + REAL(t.duration * REAL(k) / REAL(n)))
                te = REAL(t.begin + t.duration) if k == n - 1 else \
                    REAL(t.begin + REAL(t.duration * REAL(k + 1) / REAL(n)))
                sub = StepTime(istep, tb, REAL(te - tb), te)
                if st.first() and tect and not self.move_structure(sub):
                    return False
                if not self.run_transport(sub):
                    return False
                if not st.first() and tect and not self.move_structure(sub):
                    return False
        if self.compaction:
            self.horizons.compact(s.top, s.columns, self.cfg.compaction,
                                  s.tectonics)
            if not self.after_process(self.compaction_row, istep):
                return False
        if not st.split() and tect:
            before = s.tectonics.copy()
            if not st.run(t, s, self.err, self.move_columns,
                          self.horizons):
                return False
            dz = s.tectonics if not before.size else s.tectonics - before
            if not self.after_process(self.structure_row, istep, dz):
                return False
        self.write_budget_step(istep)
        return self.write_step(istep, sealevel_end)

    def run_transport(self, t) -> bool:
        s = self.state
        if self.bedrock:  # The units at the top of the rock
            s.bedrock_unit, s.rock_erodibility = self.bedrock_units.update(
                s.top, s.tectonics, s.columns)
        before = s.top.copy() if self.cfg.map_erosion else None
        for p in self.transport:
            p.prepare(t, s)
        for i, p in enumerate(self.transport):
            if not p.run(t, s):
                return False
            if not self.after_process(self.transport_row[i], t.step):
                return False
        if before is not None:
            self.step_change += s.top - before
        return True

    def move_structure(self, t) -> bool:
        s = self.state
        before = s.tectonics.copy()
        if not self.structure.run(t, s, self.err, self.move_columns,
                                  self.horizons):
            return False
        s.top += s.tectonics
        dz = s.tectonics.copy() if not before.size else s.tectonics - before
        self.horizons.raise_(dz)
        return self.after_process(self.structure_row, t.step, dz)

    def after_process(self, irow, istep, dz=None) -> bool:
        top = self.state.top
        b = self.budget[irow]
        for g in (top, dz):
            if g is None:
                continue
            bad = ~np.isfinite(g.ravel(order='F'))
            if bad.any():
                i = int(np.argmax(bad))
                self.say(f'\nERROR: {b.name} made the surface NaN or '
                         f'infinite in step {istep + 1} at node (ix, iy) = '
                         f'({i % top.shape[0]}, {i // top.shape[0]})')
                return False
        cellarea = float(self.state.cellside) ** 2
        d = dz.astype(np.float64) if dz is not None else \
            top.astype(np.float64) - self.top_before.astype(np.float64)
        b.raised += float(d[d > 0].sum()) * cellarea
        b.lowered -= float(d[d < 0].sum()) * cellarea
        b.used = True
        self.top_before = top.copy()
        self.horizons.after_process(top)
        if self.cfg.budget_file:
            inv = class_inventory(self.state.columns, self.state.cellside)
            for k, x in enumerate(inv):
                d = x - self.inventory[k]
                b.change[k] += d
                b.step[k] += d
            b.in_step = True
            self.inventory = inv
        return True

    def move_columns(self, src, told):
        s = self.state
        b = self.budget[self.lateral_row]
        b.used = True
        if not len(src):
            return
        s.columns.gather([int(j) for j in src])
        cs = float(s.cellside)
        oldtop = s.top.copy()
        move_with_columns(s.top, src, told, True)
        d = s.top.astype(np.float64) - oldtop.astype(np.float64)
        b.raised += float(d[d > 0].sum()) * cs * cs
        b.lowered -= float(d[d < 0].sum()) * cs * cs
        self.horizons.move(src, told, cs, s.top.shape[0])
        if self.step_change.size:
            move_with_columns(self.step_change, src, told, False)
        if self.exhumation.size:
            move_with_columns(self.exhumation, src, told, False)
        for w in self.bs_water:  # Water depths move with the columns
            move_with_columns(w, src, told, False)
        for c in self.bs_layers:
            move_with_columns(c, src, told, False)
        if facies_on(self.cfg.facies):
            self.facies.gather([int(j) for j in src])
        if self.env_classes.on:
            self.env_classes.gather([int(j) for j in src])

    # [budget]

    def open_budget_file(self, first) -> bool:
        """Open the budget CSV; a restart from step first keeps the rows up
        to it"""
        path = self.cfg.resolve(self.cfg.budget_file)
        keep = _rows_up_to(path, first)
        parent = os.path.dirname(path)
        if parent:
            os.makedirs(parent, exist_ok=True)
        try:
            self.budget_csv = open(path, 'w', encoding='latin-1', newline='')
        except OSError:
            self.say(f"ERROR: [budget] cannot write '{path}'")
            return False
        f = self.budget_csv
        f.write('step,time_ka,process' +
                ''.join(f',SED{k + 1}'
                        for k in range(SedColumn.num_classes())) + ',all\n')
        for line in keep:
            f.write(line + '\n')
        return True

    def write_budget_step(self, istep):
        if not self.cfg.budget_file:
            return
        f = self.budget_csv
        time = format_g(REAL(self.state.time + self.cfg.time.step_duration))
        for b in self.budget:
            if not b.in_step:
                continue
            total = 0.0
            row = [f'{istep + 1},{time},"{b.name}"']  # quoted: names may
            for d in b.step:                          # hold commas
                row.append(f',{d:.3f}')
                total += d
            row.append(f',{total:.3f}\n')
            f.write(''.join(row))
            b.step = [0.0] * len(b.step)
            b.in_step = False
        f.flush()

    def report_class_budget(self):
        if not self.cfg.budget_file:
            return
        nc = SedColumn.num_classes()
        self.say('Grain-class budget of the run (km3; change by each process '
                 'of the volume of each class in the layers above the '
                 'basement (sediment taken from the basement counts as '
                 "supply); per step in "
                 f"'{self.cfg.resolve(self.cfg.budget_file)}'):")
        self.say(f'  {"process":<20}' +
                 ''.join(f'{"SED" + str(k + 1):>11}' for k in range(nc)) +
                 f'{"all":>11}')

        def km3(x):  # no -0.0000
            return 0.0 if abs(x) < 5e-14 else x * 1e-9

        def row(name, v):
            total = 0.0
            line = f'  {name:<20}'
            for k in range(nc):
                line += f'{km3(v[k]):11.4f}'
                total += v[k]
            self.say(line + f'{km3(total):11.4f}')

        sums = [0.0] * nc
        for b in self.budget:
            if not b.used:
                continue
            row(b.name, b.change)
            for k in range(nc):
                sums[k] += b.change[k]
        row('sum', sums)
        end = class_inventory(self.state.columns, self.state.cellside)
        row('grid end - start', [end[k] - self.inventory_start[k]
                                 for k in range(nc)])

    def write_step(self, istep, sealevel_end) -> bool:
        s = self.state
        out = s.output
        if not gw.write_string(out, '', ''):
            self.say(f"\nERROR: cannot write the result file '{out}': does "
                     'its folder exist, and may it be written?')
            return False
        s.time = REAL(s.time + self.cfg.time.step_duration)
        if s.time <= self.timelast:
            self.say(f'\nWARNING: time goes back: {format_g(self.timelast)} '
                     f'to {format_g(s.time)} ka')
        gw.write_float(out, 'TIME', s.time)
        self.timelast = s.time
        gw.write_float(out, 'SEALEVEL', sealevel_end)
        st = self.structure
        tect = st.on()
        split = st.split() and tect
        surface = s.top - s.tectonics if split else s.top
        gw.write_grid(out, surface_name(s.time), surface)
        self.horizons.add(surface)
        self.sealevel_last = sealevel_end
        if self.step_callback is not None:
            self.last_top = surface.copy()
        if not st.split() and tect:
            s.top += s.tectonics
        if self.cfg.backstrip.on:  # The surface now includes the tectonics
            self.bs_sea.append(REAL(sealevel_end))
            self.bs_water.append((REAL(sealevel_end) - s.top).astype(REAL))
        if self.layer_counts:
            self.bs_layers.append(layer_counts(s.columns))
            self.layer_times.append(REAL(s.time))
        s.columns.write_sed(out, 'SED')
        if self.cfg.provenance.on:
            for t, name in enumerate(self.cfg.provenance.sources):
                gw.write_grid(out, source_keyword(name),
                              source_fraction(s.columns, t))
        env = None
        if self.env_classes.on:
            env = self.env_classes.after_step(s.columns, s.top, sealevel_end,
                                              s.cellside, s)
            gw.write_grid(out, 'ENV_CLASS', env)
        if facies_on(self.cfg.facies):
            gw.write_grid(out, 'FACIES', self.facies.after_step(
                s.columns, s.top, sealevel_end, env))
        if self.sequence.on():  # The surface includes the tectonics
            acc, ats, tract = self.sequence.end_step(
                istep, s.time, s.top, s.tectonics, s.columns, sealevel_end)
            gw.write_grid(out, 'ACCOMMODATION', acc)
            gw.write_grid(out, 'A_TO_S', ats)
            gw.write_grid(out, 'SYSTEMS_TRACT', tract)
        for name, m in (('WAVE_ERG_MAP', s.wave_energy),
                        ('WAVE_ERGVX_MAP', s.wave_energy_x),
                        ('WAVE_ERGVY_MAP', s.wave_energy_y),
                        ('WAVE_CUR_VX_MAP', s.current_x),
                        ('WAVE_CUR_VY_MAP', s.current_y),
                        ('TURBIDITY_MAP', s.turbidity),
                        ('WAVE_HEIGHT', s.wave_height),
                        ('SFLOW_DISCHARGE_MAP', s.sheet_discharge),
                        ('SFLOW_DEPTH_MAP', s.sheet_depth),
                        ('LD_DISCHARGE', s.ld_discharge),
                        ('LD_EROSION', s.ld_erosion),
                        ('LD_DEPOSITION', s.ld_deposition),
                        ('LD_RAIN', s.ld_rain),
                        ('HEE_DEPOSIT', s.hee_deposit),
                        ('HEE_EROSION', s.hee_erosion),
                        ('HEE_FLOW_DEPTH', s.hee_flow_depth),
                        ('HEE_SPEED', s.hee_speed),
                        ('TIDE_VELOCITY_MAP', s.tide_velocity),
                        ('PELAGIC_MAP', s.pelagic),
                        ('SLOPE_FAILURE_MAP', s.slope_failure),
                        ('EXPOSURE_MAP', s.exposure),
                        ('KARST_MAP', s.karst),
                        ('CEMENT_MAP', s.cement),
                        ('TOC_MAP', s.toc),
                        ('OXYGEN_MAP', s.oxygen),
                        ('BEDROCK_UNIT_MAP', s.bedrock_unit),
                        ('TECTONICS', s.tectonics)):
            if m.size:
                gw.write_grid(out, name, m)
        for name, m in s.env_maps.items():
            gw.write_grid(out, name, m)
        st.write_maps(out)
        if self.cfg.map_erosion:
            eroded = np.clip(-self.step_change, REAL(0),
                             np.finfo(REAL).max).astype(REAL)
            self.exhumation += eroded
            gw.write_grid(out, 'EROSION', eroded)
            gw.write_grid(out, 'EXHUMATION', self.exhumation)
        return True

    def report_budget(self):
        if not any(b.used for b in self.budget):
            return
        self.say('Surface budget of the run (km3; volume by which each '
                 'process raised and lowered the surface):')
        self.say(f'  {"process":<20}{"raised":>12}{"lowered":>12}'
                 f'{"net":>12}')
        for b in self.budget:
            if not b.used:
                continue
            up, down = b.raised * 1e-9, b.lowered * 1e-9
            self.say(f'  {b.name:<20}{up:12.4f}{down:12.4f}'
                     f'{up - down:12.4f}')
        for i, p in enumerate(self.transport):
            if self.budget[self.transport_row[i]].used:
                p.report_totals()
        self.report_class_budget()
        self.sequence.report(self.say)

    # Export

    def export_result(self):
        """[export] files (ParaView, NetCDF, reservoir and mapping grids)"""
        cfg = self.cfg
        if not cfg.exports:
            return
        output = self.state.output
        if not output:
            self.say('WARNING: [export] needs a result file (the result went '
                     'to the standard output); nothing exported')
            return
        every = max(1, int(math.floor(float(cfg.export_every) + 0.5)))
        try:
            res = read_result_steps(output)
        except ExportError as e:
            self.say(f'WARNING: export failed: {e}')
            return
        # Porosity law of the layers for the reservoir export: that of
        # [synthetic], else that of [compaction]
        opt = ExportOptions()
        if cfg.synthetic.on:
            opt.porosity = [float(x) for x in cfg.synthetic.porosity]
            opt.decay = [float(x) for x in cfg.synthetic.decay]
        elif self.compaction:
            opt.porosity = [float(x) for x in cfg.compaction.porosity]
            opt.decay = [float(x) for x in cfg.compaction.decay]
        # With provenance the values are per copy (class-major): one per class
        prov = cfg.provenance
        ngroup = len(prov.sources)
        if ngroup > 1:
            for name in ('porosity', 'decay'):
                v = getattr(opt, name)
                if len(v) == prov.nclass * ngroup:
                    setattr(opt, name, [v[k * ngroup]
                                        for k in range(prov.nclass)])
        for e in cfg.exports:
            path = cfg.resolve(e)
            try:
                export_result(res, path, every, opt)
                self.say(f"Exported '{path}'")
            except ExportError as err:
                self.say(f'WARNING: export failed: {err}')

    # Postprocessing

    def postprocess(self):
        command = self.cfg.postprocess if self.cfg else ''
        if not command:
            return
        curpath = os.getcwd()
        folder = self.cfg.folder
        if folder:
            os.chdir(folder)
        self.say(f"\n\nPostprocessing command '{command}'")
        self.say(f"  will be run in directory '{os.getcwd()}'")
        iret = subprocess.call(command, shell=True)
        if iret == 0:
            self.say('Postprocessing command completed')
        else:
            self.say(f'Postprocessing command failed with code {iret}')
        if folder:
            os.chdir(curpath)
