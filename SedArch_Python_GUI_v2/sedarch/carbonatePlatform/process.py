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
"""The carbonatePlatform process (runs after the paleoEnvironment one).

Each step: the automaton makes a move (every `cellular_every` steps; the
first step starts from the random state), then every factory grows by
light where it may (cellular factories only on the nodes they hold), the
growth is integrated over the step against the moving sea level, and the
sediment is laid into the top layer. Maps of the step: CARB_OCCUPANT (the
factory holding each node: 0 empty, 1, 2, ... in the order of the
cellular factories) and CARB_<NAME> (m laid by each factory).

Options after Burgess (2013) and the CarboCAT codes, all off by default:
per-factory squares and ranges, a depth below which a factory can
neither hold nor take a node, wave-energy limits, dry nodes left out of
the automaton (dormant or emptied), neighbours weighed by their depth
difference, production scaled by the number of like neighbours, a bell
depth profile, a production curve in time, and occupancy by the nearest
wave-energy optimum instead of the automaton.

Active layer after Hidding et al. (2026), off by default
(settling_half_life = 0): what the factories make, and what breaks down
from the top of the deposit under water (breakdown_rate), goes into a
loose layer that moves down the slope and shoreward and settles with the
half-life, as the transported sediment of each factory (transport.py).
Extra maps then: CARB_ACTIVE_LAYER (m of loose sediment at the end of the
step) and CARB_SETTLED (m settled in the step).

Downslope transport after CarboCATLite (steepest slope), off by default
(downslope_transport = false): a share of what each held node makes
goes as one flow to the lowest neighbour, lays where the slope is
gentle, and is laid as the transported sediment of the factory; with
the statistics it is a facies of its own (carried_<name>). Extra map: CARB_CARRIED (m laid by the
transport in the step).

Cross-platform transport after Masiero et al. (2020) and the 2025
CarboCAT, with gravity flows after Lobyte3D (Burgess et al. 2019), off by
default (cross_platform_transport = false; crossplatform.py): a share of
what each node makes is entrained by a current and the slope and carried
in suspension, as bedload or as gravity flows; with the statistics it is
a facies of its own. Extra maps: CARB_CARRIED (m laid by the currents)
and CARB_GRAVITY (m laid by gravity flows) in the step.

Seismic after Li and AlKawai (2026), off by default
([carbonatePlatform.seismic]): one row is recorded through the run and,
at the end, taken through textures, compaction, diagenesis and rock
physics to synthetic sections (seismic.py), written as SEG-Y beside the
result with a table of measures by zone.

With platform_trajectory the platform top of each step (the water
shallower than where the deepest factory makes platform_top_rate), its
largest connected area and centroid go to carbonate_platform_top.csv and
the backstepping time, distance and metric of the 2025 CarboCAT to the
log.
"""

from __future__ import annotations

import math
import os
import sys

import numpy as np

from ..io.records import Record
from ..io.seismic_files import SeismicFileError, SegyTrace, write_segy
from ..io.numbers import format_g
from ..numerics import REAL
from ..paleoEnvironment.process import _slope, lay_fresh
from ..processes.base import Process, move_grid
from . import automaton as ca
from . import crossplatform as cp
from . import environment as ev
from . import production as pp
from . import seismic as sm
from . import statistics as st
from . import trajectory as tj
from . import transport as tr
from .settings import DRHO


def map_names(s):
    out = ['CARB_OCCUPANT'] if s.cellular else []
    out += [f'CARB_{f.name.upper()}' for f in s.factories]
    if s.settling_half_life > 0:
        out += ['CARB_ACTIVE_LAYER', 'CARB_SETTLED']
    if s.statistics:
        out += ['CARB_FACIES']
    return out


class CarbonatePlatform(Process):
    draw = (-1, 0)  # step and sub-step of the last call
    part = 1.0      # of the time step that this call covers
    name = 'carbonate platform'

    def __init__(self, cfg, log=sys.stderr):
        super().__init__(cfg, log)
        s = cfg.platform
        F = s.factories
        self.max_rate = np.array([f.max_rate for f in F], np.float64)
        self.extinction = np.array([f.extinction for f in F], np.float64)
        self.saturation = np.array([f.saturation for f in F], np.float64)
        self.pelagic = np.array([f.pelagic for f in F], np.bool_)
        # code of each factory in the automaton (0: not cellular)
        self.code = np.zeros(len(F), np.int16)
        k = 0
        for i, f in enumerate(F):
            if f.cellular:
                k += 1
                self.code[i] = k
        self.ncell = k
        self.priority = np.arange(1, k + 1, dtype=np.int16)
        cells = [f for f in F if f.cellular]
        self.reach = np.array([2] + [f.reach for f in cells], np.int64)
        self.survive = np.array([(0, 0)] + [f.survive for f in cells],
                                np.float64)
        self.colonise = np.array([(0, 0)] + [f.colonise for f in cells],
                                 np.float64)
        self.shape = pp.shape_array(F)
        self.max_depth = np.array([self._max_depth(f, cfg.platform)
                                   for f in cells], np.float64)
        self.own_count = None    # like neighbours of the held factory
        self.covered = None      # nodes transport laid on since the move
        self.abandoned = 0       # nodes emptied by abandon_below
        self.clastic_prev = None  # clastic thickness per column, last step
        self.clastic_peak = 0.0   # highest clastic rate at a node, m/ka
        self.quality_low = {}     # (factory, key): lowest factor, value
        self.supply_lost = 0.0    # m3 not made for want of supply
        self.supply_min = 1.0     # lowest supply share where made
        self.soil = 0.0           # m3 altered to soil
        self.soil_map = None      # m altered to soil per node so far
        self.state = None        # (nx, ny) int16 occupant
        self.moved = -1          # last step the automaton moved
        self.produced = np.zeros(len(F))  # m3 per factory over the run
        self.substeps = 0
        self.initial_written = False
        # active layer
        self.loose = None        # (nf, nx, ny) m of loose sediment
        self.d = np.array([f.slope_transport for f in F], np.float64)
        self.a = np.array([f.drift_speed for f in F], np.float64)
        self.k = np.array([f.drift_decay for f in F], np.float64)
        self.ex, self.ey = tr.directions(F)
        self.extra = tr.extra_fields(F)
        self.settled = np.zeros(len(F))   # m3 per factory over the run
        self.broken = 0.0                 # m3 taken back over the run
        self.shed = np.zeros(len(F))      # m3 made beyond the room and
        #                                   carried away (shed_excess)
        self.carried = np.zeros(len(F))   # m3 carried onshore or
        #                                   downslope per factory
        # factories whose carried sediment the statistics keep apart
        self.moving = ([i for i, f in enumerate(F)
                        if f.cellular and f.transport_fraction > 0]
                       if s.downslope_transport else
                       [i for i, f in enumerate(F)
                        if f.transport_fraction > 0]
                       if s.cross_platform_transport else [])
        self.gravity = np.zeros(len(F))   # m3 laid by gravity flows
        self.lost = np.zeros(len(F))      # m3 carried off the grid
        self.carry_moves = 0
        self.moves = 0                    # most transport sub-steps
        self.courant_max = 0.0    # fixed sub-steps: largest Courant number
        self.loose_min = 0.0      # euler/rk4: least loose value (m)
        self.unlaid = 0.0         # euler/rk4: negative settling (m3)
        self._cs2 = 0.0
        # facies record (statistics): facies and m laid per step and node
        self.rec_fac = []
        self.rec_thick = []
        self.rec_entropy = []     # spatial entropy of the occupancy
        self.entropy0 = None      # that of the random start
        self.cur_step = -1
        self.cur_amt = None       # (n, nf) m laid by each factory
        self.cur_net = None       # (n,) m net
        self.cur_w = None         # (n,) m water at the end of the step
        self.sea_now = 0.0
        self.sec = None           # [carbonatePlatform.seismic] record
        # platform_trajectory: cutoff depth (m), its factory, and per
        # step (time ka, sea m, areas, cells of the largest, centroid x, y
        # in cells)
        self.cut, self.cut_factory = self._cutoff(s)
        self.track = []

    @staticmethod
    def _cutoff(s):
        """Water depth (m) at which the production of the factory that
        reaches deepest falls to platform_top_rate (2025 CarboCAT), and
        that factory's index; (nan, -1) without benthic factories"""
        best, k = np.nan, -1
        for i, f in enumerate(s.factories):
            if f.pelagic:
                continue
            rate = lambda w, f=f: float(pp.profile_rate(f, w, s.insolation))
            d = tj.cutoff_depth(rate, s.platform_top_rate)
            if k < 0 or d > best:
                best, k = d, i
        return best, k

    @staticmethod
    def _max_depth(f, s):
        """Depth (m) below which f can neither hold nor take a node"""
        if f.max_depth is None:
            return np.inf
        if f.max_depth != 'light':
            return float(f.max_depth)
        if f.profile == 'bell':  # factor 1e-6 of max_rate
            return f.peak_depth + f.width * 1e6 ** (0.5 / f.sharpness)
        if f.profile == 'table':  # below the last knot with a factor
            d, v = f.depth_table[:, 0], f.depth_table[:, 1]
            if v[-1] > 0:
                return np.inf
            k = np.nonzero(v > 0)[0]
            return float(d[k[-1] + 1]) if k.size else 0.0
        if f.extinction <= 0:
            return np.inf
        # tanh(I e^(-kw) / Ik) = 1e-6 (as CarboCAT)
        return float(np.log(s.insolation / (f.saturation * 1e-6))
                     / f.extinction)

    def describe(self):
        s = self.cfg.platform
        g = format_g
        ins = ('curve' if s.insolation_curve is not None
               else f'{g(s.insolation)} W/m2')
        self.say(f'  carbonate platform: {len(s.factories)} factory(ies), '
                 f'insolation {ins}')
        if s.cellular:
            if s.occupancy == 'wave_energy':
                self.say('    occupancy: nearest wave-energy optimum')
            else:
                self.say(f'    automaton: 5 x 5 square, survive '
                         f'{s.survive[0]}-{s.survive[1]}, colonise '
                         f'{s.colonise[0]}-{s.colonise[1]}, edges '
                         f'{s.edges}, every {s.cellular_every} step(s), '
                         f'seed {s.random_seed}')
            if s.on_exposure != 'nothing':
                self.say(f'    dry nodes: {s.on_exposure}' +
                         (', found at the sea level of the end of the step'
                          if s.exposure_at == 'end' else ''))
            if s.colonise_by == 'production':
                self.say('    an empty node goes to the factory that makes '
                         'most there (2025 CarboCAT)')
            if s.covered_nodes == 'recolonise':
                self.say('    a held node that transport laid on must meet '
                         'the colonise range again (2025 CarboCAT)')
            if s.neighbour_depth_limit > 0:
                self.say(f'    neighbours weighed by depth difference, '
                         f'limit {g(s.neighbour_depth_limit)} m')
        if s.production_curve is not None:
            self.say('    production curve in time')
        if s.settling_half_life > 0:
            self.say(f'    active layer: settling half-life '
                     f'{g(s.settling_half_life)} ka, breakdown '
                     f'{g(s.breakdown_rate)} m/ka')
            if s.transport_solver != 'exact' or s.transport_substeps > 0:
                name = {'exact': 'exact source and settling',
                        'euler': 'forward Euler',
                        'rk4': 'fourth-order Runge-Kutta'}
                self.say(f'    active layer solver: '
                         f'{name[s.transport_solver]}, ' +
                         (f'{s.transport_substeps} sub-steps a step'
                          if s.transport_substeps > 0 else
                          'sub-steps as the Courant number and the '
                          'half-life need'))
            if s.loose_in_depth:
                self.say('    the factories see the water above the loose '
                         'layer')
            if s.reworked_above_sea > 0:
                self.say(f'    breakdown and transport reach '
                         f'{g(s.reworked_above_sea)} m above sea level')
        if s.supply_mixing > 0:
            self.say(f'    carbonate supply: mixing {g(s.supply_mixing)} '
                     f'm2/s, yield {g(s.supply_yield)} m per m of water, '
                     f'open sea from {g(s.open_sea_depth)} m')
        if s.soil_rate > 0:
            self.say(f'    soil: dry platform sediment altered to sediment '
                     f'{s.soil_sediment} at {g(s.soil_rate)} m/ka, down to '
                     f'{g(s.soil_depth)} m')
        if s.shallowest_production > 0:
            self.say(f'    no growth in water shallower than '
                     f'{g(s.shallowest_production)} m')
        if s.onshore_transport != 'none':
            self.say(f'    onshore transport: {s.onshore_transport} to the '
                     f'{s.onshore_direction}' +
                     (f', wave length {g(s.wave_length)} m, sensitivity '
                      f'{g(s.refraction_sensitivity)}'
                      if s.onshore_transport == 'refracted' else '') +
                     f', laid under {g(s.deposit_depth[0])} +- '
                     f'{g(s.deposit_depth[1])} m of water, flow stress '
                     f'{g(s.flow_stress)} Pa (depth '
                     f'{g(s.flow_stress_depth)} m)')
        if s.downslope_transport:
            self.say(f'    downslope transport: one flow to the lowest '
                     f'neighbour, {g(s.downslope_keep)} laid where the slope '
                     f'is under the gradient, flows under '
                     f'{g(s.downslope_stop)} m laid (CarboCATLite)')
        if s.cross_platform_transport:
            cur = (f'the flow of [paleoEnvironment.water], bed stress '
                   f'rho_w {g(s.drag_coefficient)} |v| v'
                   if s.current_field else
                   f'{g(s.flow_stress)} Pa at the surface (depth '
                   f'{g(s.flow_stress_depth)} m, none below '
                   f'{g(s.current_depth_limit)} m) to '
                   f'{g(s.current_azimuth)} deg +- '
                   f'{g(s.current_azimuth_spread)}')
            crit = (f'critical stress Shields {g(s.shields_threshold)} '
                    f'(Prager et al. 1996), ' if s.shields_threshold > 0
                    else '')
            sus = ('suspension where the shear velocity beats the '
                   'settling speed of the grains, laid at that speed '
                   '(Ferguson and Church 2004; Bagnold 1966)'
                   if s.settling_from_grain_size else
                   f'suspension under '
                   f'{g(s.suspension_grain_size * 1000)} mm (laid '
                   f'{g(s.suspension_settle)} a cell)')
            self.say(f'    cross-platform transport: current {cur}, '
                     f'{crit}{sus}, gravity flows '
                     f'Cv {g(s.gravity_concentration)}, stop at '
                     f'{g(s.gravity_stop_speed)} m/s, lobe share '
                     f'{g(s.gravity_deposit_share)} + '
                     f'{g(s.gravity_deposit_growth)} t, dispersion '
                     f'{g(s.gravity_dispersion)} (Masiero et al. 2020; '
                     f'Burgess et al. 2019)')
        if s.platform_trajectory:
            if self.cut_factory < 0:
                self.say('    platform trajectory: no benthic factory, '
                         'none recorded')
            else:
                self.say(f'    platform trajectory: platform top where the '
                         f'water is under {g(self.cut)} m (where '
                         f'{s.factories[self.cut_factory].name} makes '
                         f'{g(s.platform_top_rate)} m/ka; Wang et al. 2026)')
        if s.statistics:
            node = (f'node ({s.statistics_node[0]}, {s.statistics_node[1]})'
                    if s.statistics_node else 'the centre node')
            self.say(f'    facies statistics: deposit over '
                     f'{g(s.statistics_threshold)} m in a step, unit '
                     f'thicknesses at {node}')
        q = s.seismic
        if q.on:
            row = ('the centre row' if q.section_row is None else
                   f'row {q.section_row}')
            self.say(f'    seismic of {row}' +
                     (f' from {g(q.start_time)} ka' if q.start_time
                      is not None else '') +
                     f': {g(q.water_depth)} m of water, {g(q.overburden)} m '
                     f'of overburden, Ricker {g(q.frequency)} Hz, traces '
                     f'every {g(q.trace_spacing)} m, dips to '
                     f'{g(q.max_dip)} deg (Li and AlKawai 2026)')
        for f in s.factories:
            self.say(f'    {f.name}: sediment {f.sediment}, max rate '
                     f'{g(f.max_rate)} ' +
                     ('1/ka per m of water (pelagic)' if f.pelagic
                      else 'm/ka') +
                     f', extinction {g(f.extinction)} 1/m, saturation '
                     f'{g(f.saturation)} W/m2' +
                     (', cellular' if f.cellular else ''))
            extra = []
            if f.profile == 'bell':
                extra.append(f'bell at {g(f.peak_depth)} m, width '
                             f'{g(f.width)} m, sharpness {g(f.sharpness)}')
            if f.profile == 'table':
                extra.append('depth table ' + ', '.join(
                    f'{g(d)} m {g(v)}' for d, v in f.depth_table))
            if f.production_curve is not None:
                extra.append(f'own production curve '
                             f'({len(f.production_curve)} points)')
            if f.cellular and (f.reach != 2 or f.survive != s.survive or
                               f.colonise != s.colonise):
                extra.append(f'square {2 * f.reach + 1}, survive '
                             f'{f.survive[0]}-{f.survive[1]}, colonise '
                             f'{f.colonise[0]}-{f.colonise[1]}')
            if f.max_depth is not None:
                extra.append(f'max depth {g(self._max_depth(f, s))} m')
            if f.neighbour_production is not None:
                a = f.neighbour_production
                extra.append(f'neighbour production {a[0]}/{a[1]}/{a[2]}')
            if f.wave_energy is not None:
                extra.append(f'wave energy {g(f.wave_energy[0])}-'
                             f'{g(f.wave_energy[1])}')
            if f.wave_energy_optimum is not None:
                extra.append(f'wave energy optimum '
                             f'{g(f.wave_energy_optimum)}')
            if f.clastic_tolerance > 0:
                extra.append(f'stops at {g(f.clastic_tolerance)} m/ka of '
                             'siliciclastic accumulation')
            for k, tb in f.water_quality.items():
                extra.append(f'{k} response ' + ', '.join(
                    f'{g(a)}:{g(b)}' for a, b in tb))
            if f.abandon_below > 0:
                extra.append(f'a wet node whose community would make '
                             f'under {g(f.abandon_below)} m/ka empties')
            if f.breaks_down_to is not None and \
                    f.breaks_down_to != f.name:
                extra.append(f'breaks down to {f.breaks_down_to}' +
                             (f' ({g(f.breaks_down_share)})'
                              if f.breaks_down_share < 1 else ''))
            if s.settling_half_life > 0:
                extra.append(f'settles as sediment {f.transported_sediment}'
                             f', slope transport {g(f.slope_transport)} '
                             f'm/ka, drift {g(f.drift_speed)} m/ka '
                             f'(decay {g(f.drift_decay)} 1/m, ' +
                             ('up the slope)' if f.drift_direction ==
                              'up_slope' else
                              f'to {g(f.drift_direction)} deg)'))
            if f.drift_fields is not None:
                extra.append('further wave fields ' + ', '.join(
                    f'to {g(az)} deg {g(v)} m/ka (decay {g(k)} 1/m)'
                    for az, v, k in f.drift_fields))
            if f.transport_fraction > 0 and s.downslope_transport:
                if f.cellular:
                    extra.append(f'carried downslope '
                                 f'{g(f.transport_fraction)} as sediment '
                                 f'{f.transported_sediment}, gradient '
                                 f'{g(f.transport_gradient)} m/m, start drop '
                                 f'{g(f.start_drop)} m, carry-on chance '
                                 f'{g(f.carry_on_chance)}')
            elif f.transport_fraction > 0 and s.cross_platform_transport:
                extra.append(f'entrained {g(f.transport_fraction)} as '
                             f'sediment {f.transported_sediment}, grain '
                             f'{g(f.grain_size * 1000)} mm, repose '
                             f'{g(f.repose_angle)} deg')
            elif f.transport_fraction > 0:
                extra.append(f'carried onshore {g(f.transport_fraction)} '
                             f'as sediment {f.transported_sediment}' +
                             (f', grain {g(f.grain_size * 1000)} mm, '
                              f'repose {g(f.repose_angle)} deg'
                              if f.grain_size is not None else
                              ', no entrainment threshold'))
            if extra:
                self.say('      ' + '; '.join(extra))

    def insolation(self, t):
        s = self.cfg.platform
        if s.insolation_curve is None:
            return float(s.insolation)
        mid = float(t.begin) + 0.5 * float(t.duration)
        return float(s.insolation_curve(mid, s.insolation))

    def move_columns(self, src, state):
        super().move_columns(src, state)
        for g in (self.state, self.covered, self.own_count, self.loose):
            if g is not None and g.size:
                move_grid(g, src)
        # one value for each column, in the order ix + iy nx
        for name in ('soil_map', 'clastic_prev', 'cur_amt', 'cur_net',
                     'cur_w'):
            a = getattr(self, name)
            if a is not None and len(a) == len(src):
                setattr(self, name, a[src])
        self.rec_fac = [a[src] for a in self.rec_fac]
        self.rec_thick = [a[src] for a in self.rec_thick]

    def _initial_maps(self, s):
        shape = s.top.shape
        for name in map_names(self.cfg.platform):
            if name in s.carried:
                continue
            m = (self.state.astype(REAL) if name == 'CARB_OCCUPANT'
                 else np.zeros(shape, REAL))
            s.writer.write(Record(name, m))

    def run(self, t, s) -> bool:
        cfg = self.cfg
        ps = cfg.platform
        nx, ny = s.top.shape
        n = nx * ny
        nf = len(ps.factories)
        q = ps.seismic
        if q.on and q.section_row is not None and q.section_row >= ny:
            self.say(f'ERROR: [carbonatePlatform.seismic] section_row '
                     f'{q.section_row}: the grid has {ny} rows (0 to '
                     f'{ny - 1})')
            return False
        if self.state is None or self.state.shape != (nx, ny):
            self.state = (ca.start((nx, ny), self.ncell, ps.random_seed)
                          if self.ncell else np.zeros((nx, ny), np.int16))
            if ps.statistics:
                self.entropy0 = self._entropy()
        if not self.initial_written:
            self._initial_maps(s)
            self.initial_written = True
        dur = float(t.duration)
        if dur <= 0:
            return True
        step = int(t.step)
        self.span = t
        # each sub-step draws its own random numbers (the first: those of
        # the step, as with one sub-step)
        k = self.draw[1] + 1 if self.draw[0] == step else 0
        self.draw = (step, k)
        drawn = step + k * 2 ** 20
        # thresholds on what moves in one call are for a whole step
        part = float(t.duration) / float(cfg.time.step_duration)
        self.part = 1.0 if abs(part - 1.0) < 1e-6 else part
        curve = cfg.time.sealevel_curve
        sb = float(curve(t.begin))
        se = float(curve(t.end))
        if self.ncell and step != self.moved and \
                step % ps.cellular_every == 0:
            self._move(s, se if ps.exposure_at == 'end' else sb, t)
            self.moved = step
        ins = self.insolation(t)
        tables = [pp.pelagic_table(f.extinction, f.saturation, ins)
                  if f.pelagic else
                  (0.0, pp.table_row(f) if f.profile == 'table'
                   else np.zeros(pp.TABLE))
                  for f in ps.factories]
        dz = np.array([a for a, _ in tables], np.float64)
        table = np.array([b for _, b in tables], np.float64)
        occ = self.state.ravel(order='F')
        grows = np.empty((n, nf))
        for i in range(nf):
            grows[:, i] = (occ == self.code[i]) if self.code[i] else 1.0
            f = ps.factories[i]
            if f.neighbour_production is not None and self.code[i] and \
                    self.own_count is not None:
                grows[:, i] *= ca.neighbour_factor(
                    self.own_count.ravel(order='F'), f.neighbour_production)
        mid = float(t.begin) + 0.5 * dur
        if ps.production_curve is not None:
            grows *= float(ps.production_curve(mid, 1.0))
        for i, f in enumerate(ps.factories):
            if f.production_curve is not None:
                grows[:, i] *= float(f.production_curve(mid, 1.0))
        self.sea_now = se
        top = np.asarray(s.top, np.float64).ravel(order='F').copy()
        if ps.loose_in_depth and self.loose is not None and \
                self.loose.shape[1:] == s.top.shape:
            # the loose layer lies on the floor: the factories see the
            # water above it and it takes up room (CarboKitten issue 153)
            top += self.loose.sum(axis=0).ravel(order='F')
        if ps.shallowest_production > 0:
            shallow = (0.5 * (sb + se) - top) < ps.shallowest_production
            for i, f in enumerate(ps.factories):
                if not f.pelagic:
                    grows[shallow, i] = 0.0
        self._clastic(s, dur, grows)
        if not self._water_quality(s, grows):
            return False
        produced = np.zeros((n, nf))
        if ps.shed_excess:
            self.excess = np.zeros((n, nf))
            most = pp.grow_shed(top, sb, se, dur, grows, self.max_rate,
                                self.extinction, self.saturation, ins,
                                self.pelagic, dz, table, self.shape,
                                produced, self.excess, 1e-6)
        else:
            most = pp.grow(top, sb, se, dur, grows, self.max_rate,
                           self.extinction, self.saturation, ins,
                           self.pelagic, dz, table, self.shape, produced)
        self.substeps = max(self.substeps, most)
        share = (self._supply(s, produced, 0.5 * (sb + se), dur)
                 if ps.supply_mixing > 0 else None)
        self._abandon(grows, 0.5 * (sb + se) - top, ins, share)
        if ps.settling_half_life > 0:
            self._active(t, s, produced, sb, se)
        elif ps.downslope_transport or ps.cross_platform_transport:
            laid, amt = (self._downslope(drawn, s, produced, se)
                         if ps.downslope_transport else
                         self._cross(drawn, s, produced, se))
            if ps.statistics:
                self._record(step, s, amt, laid.sum(axis=1))
            if ps.seismic.on:
                self._section(t, s, laid, laid.sum(axis=1), se)
        elif ps.onshore_transport != 'none':
            laid = self._onshore(drawn, s, produced, se)
            if ps.statistics:
                self._record(step, s, laid, laid.sum(axis=1))
            if ps.seismic.on:
                self._section(t, s, laid, laid.sum(axis=1), se)
        else:
            self._lay_in_place(s, produced)
            if ps.statistics:
                self._record(step, s, produced, produced.sum(axis=1))
            if ps.seismic.on:
                self._section(t, s, produced, produced.sum(axis=1), se)
        self.produced += produced.sum(axis=0) * float(s.cellside) ** 2
        g = lambda a: np.asarray(a, np.float64).reshape(
            (nx, ny), order='F').astype(REAL)
        if ps.cellular:
            s.env_maps['CARB_OCCUPANT'] = self.state.astype(REAL)
        for i, f in enumerate(ps.factories):
            key = f'CARB_{f.name.upper()}'
            s.env_maps[key] = self.step_map(t, key, g(produced[:, i]))
        if ps.soil_rate > 0:
            self._soil(s, se, dur)
        if self.clastic_prev is not None:
            self.clastic_prev = ev.class_total(s.strata,
                                               self._clastic_classes(s))
        if not np.all(np.isfinite(s.top)):
            i = int(np.argmax(~np.isfinite(s.top.ravel(order='F'))))
            return self.not_number(t, 'surface', i % nx, i // nx)
        if ps.platform_trajectory and self.cut_factory >= 0:
            self._cellside = float(s.cellside)
            self._shape = (nx, ny)
            wd = se - np.asarray(s.top, np.float64)
            c, a, x, y = tj.largest_area(wd < self.cut)
            self.track.append((float(t.end), se, int(c), int(a), x, y))
        return True

    def _lay_in_place(self, s, produced):
        ps = self.cfg.platform
        nx, ny = s.top.shape
        n = nx * ny
        fresh = np.zeros((n, s.strata.nsed), REAL)
        for i, f in enumerate(ps.factories):
            fresh[:, f.sediment - 1] += produced[:, i].astype(REAL)
        z = np.asarray(s.top, REAL).ravel(order='F').copy()
        lay_fresh(s.strata, fresh, z)
        s.top[...] = z.reshape((nx, ny), order='F')

    def _onshore(self, step, s, produced, sea):
        """Onshore transport of a share of what was made (Burgess et al.
        2001; Xi and Burgess 2022): what stays is laid in place, what is
        carried is laid landward; returns what was laid (n, nf) by
        factory"""
        ps = self.cfg.platform
        F = ps.factories
        nf = len(F)
        nx, ny = s.top.shape
        n = nx * ny
        cs = float(s.cellside)
        top = np.asarray(s.top, np.float64)
        w = np.maximum(sea - top, 0.0)
        frac = np.zeros((nx, ny, nf))
        slope = None
        for i, f in enumerate(F):
            if f.transport_fraction <= 0:
                continue
            if f.grain_size is None:
                frac[:, :, i] = f.transport_fraction
                continue
            if slope is None:
                slope = _slope(top, cs)
            dg = DRHO * 9.81 * f.grain_size
            tau = dg * slope + ps.flow_stress * np.exp(
                -w / ps.flow_stress_depth)
            frac[:, :, i] = np.where(
                tau > dg * np.sin(np.radians(f.repose_angle)),
                f.transport_fraction, 0.0)
        made = np.stack([produced[:, i].reshape((nx, ny), order='F')
                         for i in range(nf)], axis=2)
        moved = made * frac
        kept = made - moved
        if ps.shed_excess:  # no room under sea level: all of it leaves
            ex = np.stack([self.excess[:, i].reshape((nx, ny), order='F')
                           for i in range(nf)], axis=2)
            moved = moved + ex
            self.shed += ex.sum(axis=(0, 1)) * cs * cs
        z = top + kept.sum(axis=2)
        rng = np.random.default_rng([ps.random_seed, step])
        mean, spread = ps.deposit_depth
        dstar = mean + spread * rng.standard_normal((nx, ny))
        d = ps.onshore_direction
        ew = d in ('east', 'west')
        wrap = (ps.edges_xy[0] == 'wrap', ps.edges_xy[1] == 'wrap')
        wx, wy = (wrap[1], wrap[0]) if ew else wrap
        zl = np.ascontiguousarray(tr.to_landward(z, d))
        refr = ps.onshore_transport == 'refracted'
        vel = (tr.wave_speed(sea - zl, ps.wave_length) if refr
               else np.zeros_like(zl))
        out = np.zeros(zl.shape + (nf,))
        tr.onshore(np.ascontiguousarray(tr.to_landward(moved, d)), zl,
                   float(sea), vel,
                   np.ascontiguousarray(tr.to_landward(dstar, d)), refr,
                   1.0 / ps.refraction_sensitivity, wx, wy, out)
        dep = np.zeros((nx, ny, nf))
        tr.to_landward(dep, d)[...] = out
        fresh = np.zeros((n, s.strata.nsed), REAL)
        for i, f in enumerate(F):
            fresh[:, f.sediment - 1] += kept[:, :, i].ravel(
                order='F').astype(REAL)
            fresh[:, f.transported_sediment - 1] += dep[:, :, i].ravel(
                order='F').astype(REAL)
        zz = np.asarray(s.top, REAL).ravel(order='F').copy()
        lay_fresh(s.strata, fresh, zz)
        s.top[...] = zz.reshape((nx, ny), order='F')
        self.carried += moved.sum(axis=(0, 1)) * cs * cs
        s.env_maps['CARB_CARRIED'] = self.step_map(
            self.span, 'CARB_CARRIED', dep.sum(axis=2).astype(REAL))
        laid = kept + dep
        return np.stack([laid[:, :, i].ravel(order='F') for i in range(nf)],
                        axis=1)

    def _downslope(self, step, s, produced, sea):
        """Downslope transport of a share of what each held node made
        (CarboCATLite, steepest slope): what stays is laid in place, what is carried goes down the slope
        over the floor with what stays laid; returns what was laid (n, nf)
        by factory and the same with the carried sediment of each moving
        factory in a column of its own (n, nf + moving factories)"""
        ps = self.cfg.platform
        F = ps.factories
        nf = len(F)
        nx, ny = s.top.shape
        n = nx * ny
        cs = float(s.cellside)
        made = np.stack([produced[:, i].reshape((nx, ny), order='F')
                         for i in range(nf)], axis=2)
        frac = np.array([f.transport_fraction if f.cellular else 0.0
                         for f in F])
        moved = made * frac
        kept = made - moved
        if ps.shed_excess:  # no room under sea level: all of it leaves
            ex = np.stack([self.excess[:, i].reshape((nx, ny), order='F')
                           for i in range(nf)], axis=2)
            moved = moved + ex
            self.shed += ex.sum(axis=(0, 1)) * cs * cs
        z = np.asarray(s.top, np.float64) + made.sum(axis=2)
        dep = np.zeros((nx, ny, nf))
        stuck = np.zeros((nx, ny, nf))
        wrap = (ps.edges_xy[0] == 'wrap', ps.edges_xy[1] == 'wrap')
        tr.steepest(np.ascontiguousarray(moved), np.ascontiguousarray(z),
                    float(sea), np.array([f.transport_gradient for f in F]),
                    np.array([f.start_drop for f in F]),
                    np.array([f.carry_on_chance for f in F]),
                    float(ps.downslope_keep), float(ps.downslope_stop),
                    cs, wrap[0], wrap[1],
                    (int(ps.random_seed) * 1000003 + int(step)) % 2 ** 32,
                    dep, stuck)
        kept += stuck
        fresh = np.zeros((n, s.strata.nsed), REAL)
        for i, f in enumerate(F):
            fresh[:, f.sediment - 1] += kept[:, :, i].ravel(
                order='F').astype(REAL)
            fresh[:, f.transported_sediment - 1] += dep[:, :, i].ravel(
                order='F').astype(REAL)
        zz = np.asarray(s.top, REAL).ravel(order='F').copy()
        lay_fresh(s.strata, fresh, zz)
        s.top[...] = zz.reshape((nx, ny), order='F')
        self.carried += (moved - stuck).sum(axis=(0, 1)) * cs * cs
        s.env_maps['CARB_CARRIED'] = self.step_map(
            self.span, 'CARB_CARRIED', dep.sum(axis=2).astype(REAL))
        col = lambda a, i: a[:, :, i].ravel(order='F')
        self._cover(dep.sum(axis=2))
        laid = np.stack([col(kept + dep, i) for i in range(nf)], axis=1)
        amt = np.stack([col(kept, i) for i in range(nf)] +
                       [col(dep, i) for i in self.moving], axis=1)
        return laid, amt

    def _carbonate_classes(self, nsed, ncopy=1):
        """Mask of the factories' classes, all their source copies"""
        ps = self.cfg.platform
        carb = np.zeros(nsed, np.bool_)
        for f in ps.factories:
            for c in (f.sediment, f.transported_sediment):
                k = (c - 1) // ncopy * ncopy
                carb[k:k + ncopy] = True
        return carb

    def _clastic_classes(self, s):
        g = s.strata.ncopy
        mask = ~self._carbonate_classes(s.strata.nsed, g)
        k = self.cfg.platform.soil_sediment
        if k is not None:
            mask[(k - 1) * g:k * g] = False
        # [cementation] turns carbonate grains into its own classes in
        # place: that is not siliciclastic input
        c = self.cfg.cementation
        for a, b in zip(np.asarray(c.from_, int), np.asarray(c.to, int)):
            if 0 < a <= mask.size and 0 < b <= mask.size and not mask[a - 1]:
                mask[b - 1] = False
        return mask

    def _clastic(self, s, dur, grows):
        """Scales grows by 1 - r / clastic_tolerance, r the siliciclastic
        accumulation rate (m/ka) since the platform's last step"""
        ps = self.cfg.platform
        if not any(f.clastic_tolerance > 0 for f in ps.factories):
            return
        now = ev.class_total(s.strata, self._clastic_classes(s))
        if self.clastic_prev is None or self.clastic_prev.shape != now.shape:
            self.clastic_prev = now
        rate = np.maximum(now - self.clastic_prev, 0.0) / dur
        self.clastic_peak = max(self.clastic_peak,
                                float(rate.max()) if rate.size else 0.0)
        for i, f in enumerate(ps.factories):
            if f.clastic_tolerance > 0:
                grows[:, i] *= ev.clastic_factor(rate, f.clastic_tolerance)

    def _water_quality(self, s, grows):
        """Scales grows by the water-quality tables of the factories, read
        from the [paleoEnvironment] fields of the step (wet nodes)"""
        from .settings import WATER_QUALITY
        ps = self.cfg.platform
        wet = None
        for i, f in enumerate(ps.factories):
            for k, table in f.water_quality.items():
                name, scale = WATER_QUALITY[k]
                m = s.env_maps.get(name)
                if m is None or np.shape(m) != s.top.shape:
                    self.say(f'ERROR: [[carbonatePlatform.factory]] '
                             f'{f.name}: {k}_response needs the field '
                             f'{name} of [paleoEnvironment]')
                    return False
                v = np.asarray(m, np.float64).ravel(order='F') * scale
                g = ev.response_factor(v, table)
                grows[:, i] *= g
                if wet is None:
                    wet = (self.sea_now - np.asarray(
                        s.top, np.float64).ravel(order='F')) > 0
                if wet.any():
                    j = int(np.argmin(np.where(wet, g, np.inf)))
                    low = self.quality_low.get((f.name, k))
                    if low is None or g[j] < low[0]:
                        self.quality_low[(f.name, k)] = (float(g[j]),
                                                         float(v[j]))
        return True

    def _supply(self, s, produced, sea, dur):
        """Scales what was made by the share of the open-sea carbonate
        left in the water at steady state (environment.supply_share)"""
        ps = self.cfg.platform
        nx, ny = s.top.shape
        depth = sea - np.asarray(s.top, np.float64)
        made = produced.sum(axis=1)
        c = ev.supply_share(depth, made / dur, float(s.cellside),
                            ps.supply_mixing, ps.supply_yield,
                            ps.open_sea_depth,
                            tuple(e == 'wrap' for e in ps.edges_xy))
        lost = made * (1.0 - c)
        self.supply_lost += float(lost.sum()) * float(s.cellside) ** 2
        k = made > 0
        if k.any():
            self.supply_min = min(self.supply_min, float(c[k].min()))
        produced *= c[:, None]
        s.env_maps['CARB_SUPPLY'] = c.reshape((nx, ny), order='F').astype(
            REAL)
        return c

    def _soil(self, s, sea, dur):
        """Alters the platform's sediment near the top of dry nodes to the
        soil class (environment.alter_to_soil); the volume stays"""
        ps = self.cfg.platform
        nx, ny = s.top.shape
        if self.soil_map is None or self.soil_map.size != nx * ny:
            self.soil_map = np.zeros(nx * ny)
        dry = (np.asarray(s.top, np.float64) > sea).ravel(order='F')
        if dry.any():
            p = s.strata
            out = ev.alter_to_soil(p.store, p.count,
                                   self._carbonate_classes(p.nsed,
                                                           p.ncopy),
                                   (ps.soil_sediment - 1) * p.ncopy, dry,
                                   ps.soil_rate * dur, ps.soil_depth,
                                   p.ncopy)
            if out.sum() > 0:
                self.soil += float(out.sum()) * float(s.cellside) ** 2
                self.soil_map += out
        # the layers already written keep their make-up: the map holds
        # the soil made so far
        s.env_maps['CARB_SOIL'] = self.soil_map.reshape(
            (nx, ny), order='F').astype(REAL)

    def _abandon(self, grows, depth, ins, share=None):
        """Empties the held nodes under water of a factory with
        abandon_below > 0 whose community would make less than it (m/ka):
        its rate at the mid-step water depth (light or bell profile) times
        its factors at the node (neighbours, clastic input, production
        curve) and the carbonate supply share. Room to grow does not count
        (a node capped at sea level stays) and dry nodes are left to
        on_exposure. Nodes shallower than shallowest_production stay too:
        their zero rate there is the intertidal rule, not a failing
        community."""
        ps = self.cfg.platform
        if not any(f.abandon_below > 0 for f in ps.factories):
            return
        nx, ny = self.state.shape
        occ = self.state.ravel(order='F')
        w = np.asarray(depth, np.float64)
        gone = np.zeros(occ.shape, np.bool_)
        for i, f in enumerate(ps.factories):
            if f.abandon_below > 0 and self.code[i]:
                r = pp.profile_rate(f, w, ins) * grows[:, i]
                if share is not None:
                    r = r * share
                gone |= (occ == self.code[i]) & (w > 0) & \
                    (w >= ps.shallowest_production) & \
                    (r < f.abandon_below)
        if gone.any():
            occ = np.where(gone, 0, occ).astype(self.state.dtype)
            self.state = occ.reshape((nx, ny), order='F')
            self.abandoned += int(gone.sum())

    def _cover(self, h):
        """Marks the nodes transport laid on (h (nx, ny) > 0) for
        covered_nodes "recolonise" only"""
        if self.cfg.platform.covered_nodes != 'recolonise':
            return
        if self.covered is None or self.covered.shape != h.shape:
            self.covered = np.zeros(h.shape, np.bool_)
        self.covered |= h > 0.0

    def _cross(self, step, s, produced, sea):
        """Cross-platform transport (Masiero et al. 2020, the 2025
        CarboCAT) with gravity flows (Burgess et al. 2019) of a share of
        what each node made; returns what was laid as _downslope does"""
        ps = self.cfg.platform
        F = ps.factories
        nf = len(F)
        nx, ny = s.top.shape
        n = nx * ny
        cs = float(s.cellside)
        made = np.stack([produced[:, i].reshape((nx, ny), order='F')
                         for i in range(nf)], axis=2)
        frac = np.array([f.transport_fraction for f in F])
        moved = made * frac
        kept = made - moved
        if ps.shed_excess:  # no room under sea level: all of it leaves
            ex = np.stack([self.excess[:, i].reshape((nx, ny), order='F')
                           for i in range(nf)], axis=2)
            moved = moved + ex
            self.shed += ex.sum(axis=(0, 1)) * cs * cs
        z = np.asarray(s.top, np.float64) + made.sum(axis=2)
        wrap = (ps.edges_xy[0] == 'wrap', ps.edges_xy[1] == 'wrap')
        seed = (int(ps.random_seed) * 1000003 + int(step)) % 2 ** 32
        if ps.current_field:  # the flow of [paleoEnvironment.water]
            m = s.env_maps
            vx = np.asarray(m.get('ENV_FLOW_X', np.zeros((nx, ny))),
                            np.float64)
            vy = np.asarray(m.get('ENV_FLOW_Y', np.zeros((nx, ny))),
                            np.float64)
            cur, slope, ux, uy, cx, cy = cp.field_stresses(
                vx, vy, z, float(sea), cs, wrap[0], wrap[1],
                ps.drag_coefficient)
        else:
            az = ps.current_azimuth
            if ps.current_azimuth_spread > 0:
                az += ps.current_azimuth_spread * float(
                    np.random.default_rng([ps.random_seed, step, 7])
                    .standard_normal())
            cx = np.full((nx, ny), math.sin(math.radians(az)))
            cy = np.full((nx, ny), math.cos(math.radians(az)))
            cur, slope, ux, uy = cp.stresses(
                z, float(sea), cs, wrap[0], wrap[1], ps.flow_stress,
                ps.flow_stress_depth, ps.current_depth_limit)
        grain = np.array([f.grain_size or 1e-3 for f in F])
        sine = np.sin(np.radians([f.repose_angle for f in F]))
        if ps.shields_threshold > 0:  # Prager et al. 1996
            crit = ps.shields_threshold * DRHO * 9.81 * grain
            sscale = ps.shields_threshold / sine
        else:
            crit = DRHO * 9.81 * grain * sine
            sscale = np.ones(nf)
        ws = (np.array([cp.settling_speed(d) for d in grain])
              if ps.settling_from_grain_size else np.zeros(nf))
        susp = np.array([f.grain_size is not None and
                         f.grain_size < ps.suspension_grain_size for f in F])
        dep = np.zeros((nx, ny, nf))
        stuck = np.zeros((nx, ny, nf))
        grav = np.zeros((nx, ny, nf))
        gdep = np.zeros((nx, ny, nf))
        lost = np.zeros(nf)
        cp.currents(np.ascontiguousarray(moved), z, float(sea), cur, slope,
                    ux, uy, cx, cy, grain, crit, susp,
                    ps.entrain_min_thickness * self.part,
                    ps.suspension_settle,
                    ps.flow_stop_thickness * self.part, wrap[0], wrap[1], seed, dep,
                    stuck, grav, lost, sscale, ws, ps.drag_coefficient, cs)
        cp.gravity(grav, z, float(sea), cs, grain, ps.gravity_concentration,
                   ps.gravity_concentration_limit, ps.gravity_stop_speed,
                   ps.gravity_deposit_share, ps.gravity_deposit_growth,
                   ps.gravity_dispersion, ps.flow_stop_thickness * self.part,
                   wrap[0],
                   wrap[1], (seed + 1) % 2 ** 32, gdep, lost,
                   ps.gravity_flow_thickness, ps.gravity_flow_thickness *
                   ps.gravity_concentration /
                   (1.0 - ps.gravity_deposit_porosity))
        kept += stuck
        alld = dep + gdep
        fresh = np.zeros((n, s.strata.nsed), REAL)
        for i, f in enumerate(F):
            fresh[:, f.sediment - 1] += kept[:, :, i].ravel(
                order='F').astype(REAL)
            fresh[:, f.transported_sediment - 1] += alld[:, :, i].ravel(
                order='F').astype(REAL)
        zz = np.asarray(s.top, REAL).ravel(order='F').copy()
        lay_fresh(s.strata, fresh, zz)
        s.top[...] = zz.reshape((nx, ny), order='F')
        self.carried += (moved - stuck).sum(axis=(0, 1)) * cs * cs
        self.gravity += gdep.sum(axis=(0, 1)) * cs * cs
        self.lost += lost * cs * cs
        s.env_maps['CARB_CARRIED'] = self.step_map(
            self.span, 'CARB_CARRIED', dep.sum(axis=2).astype(REAL))
        s.env_maps['CARB_GRAVITY'] = self.step_map(
            self.span, 'CARB_GRAVITY', gdep.sum(axis=2).astype(REAL))
        col = lambda a, i: a[:, :, i].ravel(order='F')
        self._cover(alld.sum(axis=2))
        laid = np.stack([col(kept + alld, i) for i in range(nf)], axis=1)
        amt = np.stack([col(kept, i) for i in range(nf)] +
                       [col(alld, i) for i in self.moving], axis=1)
        return laid, amt

    def _active(self, t, s, produced, sb, se):
        """Breakdown, transport and settling of the active layer over the
        step (Hidding et al. 2026, Sect. 2.4-3)"""
        ps = self.cfg.platform
        F = ps.factories
        nf = len(F)
        nx, ny = s.top.shape
        n = nx * ny
        dur = float(t.duration)
        cs = float(s.cellside)
        self._cs2 = cs * cs
        if self.loose is None or self.loose.shape != (nf, nx, ny):
            self.loose = np.zeros((nf, nx, ny))
        self._got = np.zeros(n)
        src = np.empty((nf, nx, ny))
        for i in range(nf):
            src[i] = produced[:, i].reshape((nx, ny), order='F') / dur
        nsed = s.strata.nsed
        z = np.asarray(s.top, REAL).ravel(order='F').copy()
        if ps.breakdown_rate > 0:
            # each class of the platform goes back to the first factory
            # that lays it down (made or settled)
            owner = np.full(nsed, -1, np.int64)
            for i, f in enumerate(F):
                g = s.strata.ncopy  # all source copies of the class
                for c in (f.sediment - 1, f.transported_sediment - 1):
                    for c in range(c // g * g, c // g * g + g):
                        if owner[c] < 0:
                            owner[c] = i
            carb = owner >= 0
            # swash and tides reach reworked_above_sea over sea level
            wet = (0.5 * (sb + se) + ps.reworked_above_sea -
                   z.astype(np.float64)) > 0
            need = np.where(wet, ps.breakdown_rate * dur, 0.0)
            taken = np.zeros((n, nsed))
            tr.take(s.strata.store, s.strata.count, need, carb, taken)
            names = [f.name for f in F]
            for c in np.nonzero(carb)[0]:
                i = owner[c]
                x = taken[:, c].reshape((nx, ny), order='F') / dur
                to = F[i].breaks_down_to
                if to is None or names.index(to) == i:
                    src[i] += x
                else:
                    # what breaks down joins another factory's loose
                    # sediment (e.g. framework to rubble); the rest stays
                    q = F[i].breaks_down_share
                    src[names.index(to)] += q * x
                    if q < 1:
                        src[i] += (1.0 - q) * x
            got = taken.sum(axis=1)
            self._got = got
            z = (z.astype(np.float64) - got).astype(REAL)
            self.broken += float(got.sum()) * cs ** 2
        eta = z.astype(np.float64).reshape((nx, ny), order='F')
        # the transport sees the water reworked_above_sea deeper
        sea = 0.5 * (sb + se) + ps.reworked_above_sea
        lam = np.log(2.0) / float(ps.settling_half_life)
        wrap = (ps.edges_xy[0] == 'wrap', ps.edges_xy[1] == 'wrap')
        cmax = (self.loose.max(axis=(1, 2)) +
                src.max(axis=(1, 2)) / lam)  # bound on the loose layer
        if ps.transport_substeps > 0:
            m = ps.transport_substeps
            cn = tr.courant(eta, sea, cmax, self.d, self.a, self.k, self.ex,
                            self.ey, cs, dur, wrap, self.extra) / m
            self.courant_max = max(self.courant_max, cn,
                                   lam * dur / m / np.log(2.0))
        else:
            m = tr.substeps(eta, sea, cmax, self.d, self.a, self.k, self.ex,
                            self.ey, cs, dur, wrap, extra=self.extra)
            # sub-steps no longer than the half-life, so that what moves
            # and what settles are resolved alike at any step length
            m = max(m, int(np.ceil(dur / float(ps.settling_half_life)
                                   - 1e-9)))
        self.moves = max(self.moves, m)
        h = dur / m
        settled = np.zeros((nf, nx, ny))
        if ps.transport_solver == 'exact':
            work = np.empty_like(self.loose)
            for _ in range(m):
                tr.advect(self.loose, eta, sea, self.d, self.a, self.k,
                          self.ex, self.ey, cs, h, wrap, work, self.extra)
                self.loose, work = work, self.loose
                tr.settle(self.loose, src, lam, h, eta, settled)
        else:
            for _ in range(m):
                self.loose = tr.explicit_step(
                    ps.transport_solver, self.loose, eta, sea, self.d,
                    self.a, self.k, self.ex, self.ey, cs, h, wrap, src, lam,
                    settled, self.extra)
                self.loose_min = min(self.loose_min,
                                     float(self.loose.min()))
            # negative settling cannot be laid: count what is dropped
            self.unlaid += float(np.minimum(settled, 0.0).sum()) * cs ** 2
        fresh = np.zeros((n, nsed), REAL)
        for i, f in enumerate(F):
            fresh[:, f.transported_sediment - 1] += np.maximum(
                settled[i], 0.0).ravel(order='F').astype(REAL)
        lay_fresh(s.strata, fresh, z)
        s.top[...] = z.reshape((nx, ny), order='F')
        self.settled += settled.sum(axis=(1, 2)) * cs ** 2
        s.env_maps['CARB_ACTIVE_LAYER'] = self.loose.sum(axis=0).astype(REAL)
        s.env_maps['CARB_SETTLED'] = self.step_map(
            self.span, 'CARB_SETTLED', settled.sum(axis=0).astype(REAL))
        if ps.statistics or ps.seismic.on:
            amt = np.maximum(settled, 0.0).reshape((nf, n), order='F').T
        if ps.statistics:
            self._record(int(t.step), s, amt, amt.sum(axis=1) - self._got)
        if ps.seismic.on:
            self._section(t, s, amt, amt.sum(axis=1) - self._got, sea)

    def _section(self, t, s, amt, net, sea):
        """Adds the step to the record of the seismic section: what each
        factory laid and the net (amt (n, nf), net (n,)) along the row,
        the surface after it and the sea level"""
        nx, ny = s.top.shape
        q = self.cfg.platform.seismic
        if q.start_time is not None and float(t.begin) < q.start_time - 1e-9:
            return
        iy = ny // 2 if q.section_row is None else q.section_row
        if self.sec is None:
            self.sec = dict(laid=[], net=[], top=[], sea=[], dt=[], time=[],
                            row=iy, cellside=float(s.cellside))
        r = self.sec
        cut = slice(iy * nx, (iy + 1) * nx)
        r['laid'].append(np.asarray(amt[cut], np.float64).T.copy())
        r['net'].append(np.asarray(net[cut], np.float64).copy())
        r['top'].append(np.asarray(s.top[:, iy], np.float64).copy())
        r['sea'].append(float(sea))
        r['dt'].append(float(t.duration))
        r['time'].append(float(t.end))

    def write_files(self, folder):
        """[carbonatePlatform.seismic]: the section to seismic, its
        measures by zone in the log and its files in folder"""
        ps = self.cfg.platform
        if ps.platform_trajectory and self.track:
            cs = self._cellside
            area, _ = self._trajectory()
            try:
                with open(os.path.join(folder, 'carbonate_platform_top.csv'),
                          'w') as fh:
                    fh.write('time_ka,sea_m,areas,largest_km2,'
                             'centroid_x_m,centroid_y_m\n')
                    for (tk, se, c, _, x, y), a in zip(self.track, area):
                        fh.write(f'{tk:.6g},{se:.6g},{c},'
                                 + (f'{a:.6g},{x * cs:.6g},{y * cs:.6g}'
                                    if c else ',,') + '\n')
            except OSError as e:
                self.say(f'ERROR: [carbonatePlatform] platform_trajectory: '
                         f'{e}')
                return False
        if not ps.seismic.on or not self.sec or not self.sec['net']:
            return True
        q = ps.seismic
        r = self.sec
        rec = {k: np.array(r[k]) for k in ('laid', 'net', 'top', 'sea', 'dt',
                                            'time')}
        F = ps.factories
        res = sm.run_chain(rec, r['cellside'], [f.textures for f in F], q)
        names = [f.name for f in F]
        m, czone, tzone = sm.measures(res, names, q.fair_weather_wave_base,
                                      q.meteoric_time)
        say = self.say
        em = res['em']
        say(f'  carbonate platform, seismic of row {r["row"]} (Li and '
            f'AlKawai 2026): {len(res["x"])} columns, '
            f'{len(em.x)} traces of {format_g(q.trace_spacing)} m, Ricker '
            f'{format_g(q.frequency)} Hz; platform top '
            f'{format_g(q.overburden)} m under the sea floor at '
            f'{format_g(q.water_depth)} m')
        say(f'    {"zone":<48}{"interior":>10}{"margin":>10}{"slope":>10}'
            f'{"basin":>10}')
        rows = []
        for k, v in m.items():
            txt = ''.join(f'{"-":>10}' if not math.isfinite(a) else
                          f'{a:>10.4g}' for a in map(float, v))
            say(f'    {k:<48}{txt}')
            rows.append(k.replace(',', ';') + ',' + ','.join(
                '' if not math.isfinite(float(a)) else f'{float(a):.6g}'
                for a in v))
        ok = True
        try:
            with open(os.path.join(folder, 'carbonate_zones.csv'), 'w') as fh:
                fh.write('measure,interior,margin,slope,basin\n')
                fh.write('\n'.join(rows) + '\n')
            self._write_sections(folder, res, tzone)
        except (OSError, SeismicFileError) as e:
            say(f'ERROR: [carbonatePlatform.seismic]: {e}')
            ok = False
        return ok

    def _write_sections(self, folder, res, tzone):
        q = self.cfg.platform.seismic
        em = res['em']
        x = em.x
        head = ['Carbonate platform section to seismic, row '
                f'{self.sec["row"]}', f'traces every {q.trace_spacing:g} m']

        def write(name, what, dt, data, depth=False):
            traces = [SegyTrace(inline_no=1, crossline_no=j + 1,
                                x=float(x[j]), y=0.0,
                                samples=np.asarray(data[:, j], np.float32))
                      for j in range(data.shape[1])]
            text = head + [what] + (
                [f'depth section: one sample per {q.depth_step:g} m, the '
                 'sample interval in ms is metres'] if depth else [])
            write_segy(os.path.join(folder, name), text, dt, traces)

        write('carbonate_level1.sgy', 'level 1: 1-D convolution, two-way '
              'time', q.sample_interval, res['l1'])
        write('carbonate_level2.sgy', 'level 2: point-spread image in '
              'time', q.sample_interval, res['l2'])
        write('carbonate_impedance.sgy', 'impedance (m/s g/cm3) in depth',
              q.depth_step, em.impedance, True)
        write('carbonate_velocity.sgy', 'P-wave velocity (m/s) in depth',
              q.depth_step, em.vp, True)
        lay = em.layer
        k = np.maximum(lay, 0)
        cols = np.arange(lay.shape[1])
        phi = np.array([np.interp(x, res['x'], a)
                        for a in res['dia_phi']])
        tex = np.argmax(np.array([[np.interp(x, res['x'], a) for a in t]
                                  for t in res['tex'].transpose(1, 0, 2)]),
                        axis=0)
        write('carbonate_porosity.sgy', 'porosity in depth (0 outside the '
              'platform)', q.depth_step,
              np.where(lay >= 0, phi[k, cols], 0.0), True)
        write('carbonate_texture.sgy', 'texture in depth: 0 none, 1 '
              'boundstone ... 6 argillaceous', q.depth_step,
              np.where(lay >= 0, tex[k, cols] + 1, 0), True)

    def _flush(self):
        if self.cur_amt is None:
            return
        self.rec_fac.append(self._facies(self.cur_amt, self.cur_net,
                                         self.cur_w))
        self.rec_thick.append(self.cur_net.astype(np.float32))
        if self.state is not None:
            self.rec_entropy.append(self._entropy())
        self.cur_amt = self.cur_net = self.cur_w = None

    def _entropy(self):
        ex = self.cfg.platform.edges_xy
        return st.spatial_entropy(self.state, (ex[0] == 'wrap',
                                               ex[1] == 'wrap'))

    def _facies(self, amt, net, w=None):
        """Facies laid in the step: 0 none, the largest column of amt (1 ..
        nf: the factories, then with downslope_transport the carried
        sediment of each moving factory), or with tidal_range nf + 1
        intertidal (water at the end of the step under the range) and
        nf + 2 supratidal (above sea level; Xi and Burgess 2022), nf the
        number of columns"""
        ps = self.cfg.platform
        fac = np.argmax(amt, axis=1) + 1
        if ps.tidal_range > 0 and w is not None:
            nf = amt.shape[1]
            fac = np.where(w < ps.tidal_range, nf + 1, fac)
            fac = np.where(w < 0, nf + 2, fac)
        return np.where(net > ps.statistics_threshold, fac,
                        0).astype(np.uint8)

    def _record(self, step, s, amt, net):
        """Adds what the platform laid at each node (amt (n, nf) by
        factory, net (n,)) to the record of the step"""
        if step != self.cur_step:
            self._flush()
            self.cur_step = step
        if self.cur_amt is None:
            self.cur_amt = np.zeros(amt.shape)
            self.cur_net = np.zeros(net.shape)
        self.cur_amt += amt
        self.cur_net += net
        nx, ny = s.top.shape
        self.grid_xy = (nx, ny)
        self.cur_w = self.sea_now - np.asarray(s.top, np.float64).ravel(
            order='F')
        s.env_maps['CARB_FACIES'] = self._facies(
            self.cur_amt, self.cur_net, self.cur_w).reshape((nx, ny),
                                                order='F').astype(REAL)

    def _move(self, s, sea, t=None):
        """One move of the occupancy (automaton or wave-energy choice)"""
        ps = self.cfg.platform
        nx, ny = s.top.shape
        depth = sea - np.asarray(s.top, np.float64)
        cells = [f for f in ps.factories if f.cellular]
        erg = (np.asarray(s.wave_energy, np.float64)
               if s.wave_energy.shape == (nx, ny) else np.zeros((nx, ny)))
        allowed = np.ones((nx, ny, self.ncell + 1), np.bool_)
        for k, f in enumerate(cells, 1):
            if np.isfinite(self.max_depth[k - 1]):
                allowed[:, :, k] &= depth < self.max_depth[k - 1]
            if f.wave_energy is not None:
                allowed[:, :, k] &= ((erg >= f.wave_energy[0]) &
                                     (erg <= f.wave_energy[1]))
        if ps.occupancy == 'wave_energy':
            # each wet node to the factory of the nearest optimum
            opt = np.array([f.wave_energy_optimum for f in cells])
            pick = np.argmin(np.abs(erg[:, :, None] - opt), axis=2) + 1
            ok = np.take_along_axis(allowed, pick[:, :, None], 2)[:, :, 0]
            self.state = np.where((depth > 0.001) & ok, pick,
                                  0).astype(np.int16)
            return
        dry = depth <= 0.001
        if ps.on_exposure == 'nothing':
            active = np.ones((nx, ny), np.bool_)
        else:
            active = ~dry
            if ps.on_exposure == 'empty':
                self.state = np.where(dry, 0, self.state).astype(np.int16)
        out = np.empty_like(self.state)
        own = np.zeros((nx, ny))
        rate = None
        if ps.colonise_by == 'production':
            # what each factory would make at the node's depth
            ins = self.insolation(t) if t is not None else ps.insolation
            w = np.maximum(depth, 0.0)
            rate = np.zeros((nx, ny, self.ncell + 1))
            for k, f in enumerate(cells, 1):
                rate[:, :, k] = pp.profile_rate(f, w, ins)
        cov = None
        if ps.covered_nodes == 'recolonise':
            cov = (self.covered if self.covered is not None and
                   self.covered.shape == (nx, ny)
                   else np.zeros((nx, ny), np.bool_))
            self.covered = np.zeros((nx, ny), np.bool_)
        ca.move_full(self.state, self.priority, self.reach, self.survive,
                     self.colonise, allowed, active, depth,
                     float(ps.neighbour_depth_limit),
                     ca.mode_of(ps.edges_xy[0]), out, own,
                     ca.mode_of(ps.edges_xy[1]), rate, cov)
        self.state = out
        self.own_count = own
        self.priority = np.roll(self.priority, -1)

    def report_totals(self):
        ps = self.cfg.platform
        for f, v in zip(ps.factories, self.produced):
            self.say(f'  carbonate platform, {f.name}: '
                     f'{format_g(v / 1e9)} km3')
        if self.substeps > 1:
            self.say(f'  carbonate platform: at most {self.substeps} '
                     'growth sub-steps in a step')
        if ps.onshore_transport != 'none':
            self.say(f'  carbonate platform, onshore transport: carried '
                     f'{format_g(self.carried.sum() / 1e9)} km3 (' +
                     ', '.join(f'{f.name} {format_g(v / 1e9)}' for f, v in
                               zip(ps.factories, self.carried)
                               if f.transport_fraction > 0) + ')')
        if ps.downslope_transport:
            self.say(f'  carbonate platform, downslope transport: carried '
                     f'{format_g(self.carried.sum() / 1e9)} km3 (' +
                     ', '.join(f'{ps.factories[i].name} '
                               f'{format_g(self.carried[i] / 1e9)}'
                               for i in self.moving) + ')')
        if ps.cross_platform_transport:
            km = lambda a: format_g(float(a) / 1e9)
            self.say(f'  carbonate platform, cross-platform transport: '
                     f'entrained {km(self.carried.sum())} km3 (' +
                     ', '.join(f'{ps.factories[i].name} '
                               f'{km(self.carried[i])}'
                               for i in self.moving) +
                     f'), laid by gravity flows {km(self.gravity.sum())} '
                     f'km3, carried off the grid {km(self.lost.sum())} km3')
            if ps.shed_excess:
                self.say(f'  carbonate platform, made beyond the room and '
                         f'shed: {km(self.shed.sum())} km3 (' +
                         ', '.join(f'{f.name} {km(v)}' for f, v in
                                   zip(ps.factories, self.shed)) + ')')
        if ps.settling_half_life > 0:
            cs2 = 0.0 if self.loose is None else float(self.loose.sum())
            self.say(f'  carbonate platform, active layer: taken back '
                     f'{format_g(self.broken / 1e9)} km3, settled '
                     f'{format_g(self.settled.sum() / 1e9)} km3, loose at '
                     f'the end {format_g(cs2 * self._cs2 / 1e9)} km3, at '
                     f'most {self.moves} transport sub-steps in a step')
            if ps.transport_substeps > 0:
                self.say(f'  carbonate platform, active layer: largest '
                         f'Courant number {format_g(self.courant_max)} '
                         f'(stable below about 1/2; a sub-step against '
                         f'the half-life counts as h / t)')
            if ps.transport_solver != 'exact':
                self.say(f'  carbonate platform, active layer: least loose '
                         f'value {format_g(self.loose_min)} m, negative '
                         f'settling not laid {format_g(0.0 - self.unlaid / 1e9)} '
                         f'km3')
            if any(f.breaks_down_to not in (None, f.name)
                   for f in ps.factories):
                self.say('  carbonate platform, active layer: settled ' +
                         ', '.join(f'{f.name} {format_g(v / 1e9)}' for f, v
                                   in zip(ps.factories, self.settled)) +
                         ' km3')

        if any(f.clastic_tolerance > 0 for f in ps.factories):
            self.say(f'  carbonate platform: siliciclastic accumulation up '
                     f'to {format_g(self.clastic_peak)} '
                     'm/ka at a node')
        for (name, k), (lo, v) in self.quality_low.items():
            self.say(f'  carbonate platform: {name} {k} factor down to '
                     f'{format_g(lo)} (at {format_g(v)})')
        if ps.supply_mixing > 0:
            self.say(f'  carbonate platform: {format_g(self.supply_lost / 1e9)}'
                     f' km3 not made for want of carbonate supply (lowest '
                     f'share of the open sea left {format_g(self.supply_min)})')
        if ps.soil_rate > 0:
            self.say(f'  carbonate platform: {format_g(self.soil / 1e9)} km3 '
                     f'altered to soil (sediment {ps.soil_sediment})')
        if any(f.abandon_below > 0 for f in ps.factories):
            self.say(f'  carbonate platform: {self.abandoned} held nodes '
                     f'emptied for making under abandon_below')
        if ps.statistics:
            self._report_statistics()
        if ps.platform_trajectory and self.track:
            self._report_trajectory()

    def _trajectory(self):
        """Backstepping measures of the platform-top track"""
        r = np.array([row[2:] for row in self.track], np.float64)
        tt = np.array([row[0] for row in self.track])
        cs = self._cellside
        km2 = cs * cs / 1e6
        area = np.where(r[:, 0] > 0, r[:, 1] * km2, np.nan)
        dt_my = (float(np.mean(np.diff(tt))) / 1000.0 if len(tt) > 1
                 else 1.0)
        nx, ny = self._shape
        return area, tj.backstepping(area, r[:, 2], r[:, 3], dt_my, nx, ny,
                                     km2)

    def _report_trajectory(self):
        g = format_g
        area, (bst, ti, bsd, di, bsm) = self._trajectory()
        tt = [row[0] for row in self.track]
        cs = self._cellside
        has = np.isfinite(area)
        self.say(f'  carbonate platform, platform top (water under '
                 f'{g(self.cut)} m; Wang et al. 2026): largest connected area '
                 f'{g(area[has][0]) if has.any() else "-"} km2 at the first '
                 f'step with one, {g(area[-1]) if has[-1] else "none"} at '
                 f'the end, {int(has.sum())} of {len(area)} steps with a '
                 f'platform top')
        self.say(f'    backstepping time BsT {g(bst)} km2/My (fastest loss '
                 f'after step {tj.WIND_UP}, at {g(tt[ti]) if bst else "-"} '
                 f'ka), distance BsD {g(bsd)} cells ({g(bsd * cs)} m, '
                 f'to {g(tt[di]) if bsd != 1 or di else "-"} ka), metric '
                 f'BsM {g(bsm)}')

    def _report_statistics(self):
        """Facies statistics of the deposition (Burgess 2013)"""
        ps = self.cfg.platform
        self._flush()
        if not self.rec_fac:
            return
        F = ps.factories
        nx, ny = self.grid_xy
        fac = np.array(self.rec_fac)          # (steps, n)
        th = np.array(self.rec_thick)
        prog, agg = st.progradation_aggradation(fac)
        say = self.say
        say(f'  carbonate platform, facies statistics (a step deposits a '
            f'facies where the platform lays more than '
            f'{format_g(ps.statistics_threshold)} m; Burgess 2013' +
            (f'; laid in water under {format_g(ps.tidal_range)} m: '
             'intertidal, above sea level: supratidal, Xi and Burgess 2022'
             if ps.tidal_range > 0 else '') + '):')
        say(f'    stratigraphic completeness {st.completeness(fac):.3f} '
            f'({fac.shape[0]} steps x {fac.shape[1]} nodes)')
        say(f'    progradation / aggradation {prog / max(agg, 1):.4f} '
            f'({prog} vertical transitions to a different facies, {agg} '
            'to the same)')
        names = ['none'] + [f.name for f in F] + [
            'carried_' + F[i].name for i in self.moving]
        if ps.tidal_range > 0:
            names += ['intertidal', 'supratidal']
        if self.moving:
            share = np.bincount(fac.ravel(), minlength=len(names)) / fac.size
            say('    share of the map (steps x nodes) by facies: ' +
                ', '.join(f'{a} {v:.3f}' for a, v in zip(names, share)) +
                f'; carried {share[len(F) + 1:len(F) + 1 + len(self.moving)].sum():.3f}')
        w = max(8, max(len(a) for a in names) + 1)
        for title, c, first in (
                ('with the steps of no deposit (none)',
                 st.transitions(fac, len(names)), 0),
                ('from one deposit to the next',
                 st.transitions_deposited(fac, len(names)), 1)):
            pr = st.probabilities(c)
            say(f'    transition probabilities {title} (changes of facies, '
                'from the row to the column):')
            say('    ' + ' ' * w + ''.join(f'{a:>{w}}' for a in
                                          names[first:]) +
                f'{"changes":>{w + 2}}')
            for a, row, n in list(zip(names, pr, c.sum(axis=1)))[first:]:
                say(f'    {a:<{w}}' + ''.join(f'{v:>{w}.3f}'
                                             for v in row[first:]) +
                    f'{int(n):>{w + 2}}')
        if self.ncell and self.rec_entropy:
            e = np.array(self.rec_entropy)
            say(f'    spatial entropy of the factory map (Drummond and Dugan '
                f'1999: share of edge neighbours in different states, empty '
                f'one of them): start {self.entropy0:.3f}, mean of the steps '
                f'{e.mean():.3f}, range {e.min():.3f} to {e.max():.3f}, end '
                f'{e[-1]:.3f}')
        ix, iy = ps.statistics_node or (nx // 2, ny // 2)
        if ix >= nx or iy >= ny:
            say(f'    statistics_node ({ix}, {iy}) is outside the grid '
                f'({nx} x {ny}): no thickness test')
            return
        k = ix + iy * nx
        u = st.units(fac[:, k], th[:, k])
        n, mean, d, p = st.ks_exponential(u)
        if n < 2:
            say(f'    node ({ix}, {iy}): {n} facies unit(s), no thickness '
                'test')
            return
        verdict = ('an exponential cannot be rejected (p >= 0.10)'
                   if p >= 0.10 else 'unlikely to be exponential '
                   '(p < 0.10)')
        say(f'    node ({ix}, {iy}): {n} facies units, mean '
            f'{format_g(mean)} m, largest {format_g(float(u.max()))} m; '
            f'Kolmogorov-Smirnov against an exponential of the same mean: '
            f'D {d:.3f}, p {p:.4f}: {verdict}')
        if ps.statistics_shuffles > 0 and n < 4:
            say(f'    order test: {n} units at the node are too few (4 or '
                f'more)')
        elif ps.statistics_shuffles > 0:
            seq = st.unit_facies(fac[:, k])
            n, m, pm, r_, pr = st.order_test(
                seq, u, len(names) - 1, ps.statistics_shuffles,
                ps.random_seed)

            def strength(p):
                return ('very strong evidence of order' if p < 0.01 else
                        'evidence of order' if p < 0.05 else
                        'weak evidence of order' if p <= 0.10 else
                        'no evidence of order')
            say(f'    order of the {n} units against '
                f'{ps.statistics_shuffles} shuffled successions (Burgess '
                f'2016): facies, Markov metric m {m:.3f}, pm {pm:.4f} '
                f'({strength(pm)}); thicknesses, runs metric r {r_:.3f}, '
                f'pr {pr:.4f} ({strength(pr)})')
