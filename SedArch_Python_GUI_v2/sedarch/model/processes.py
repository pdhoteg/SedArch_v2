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
"""The transport processes of a simulation, in the order they run in a
(sub-)step:
  1. channel refill: the load reworked in the previous step is put back
  2. waves: wave energy, then dispersion of sediment by the waves
  3. wave currents
  4. dispersion: slope-driven dispersion of sediment
  5. channel flow: flow, erosion and deposition, then rework
  6. sheet flow
  7. tides
  8. hillslope diffusion
  9. stream power
 10. growth: in-situ sediment growth
 11. pelagic rain
 12. slope failure
 13. karst
 14. cementation: early marine and meteoric cementation
 15. organic matter (TOC of the deposit of the step)
Each process holds its settings and what it keeps from one step to the
next; the numerical work is in sedarch.processes.
"""

from __future__ import annotations

import sys
from dataclasses import dataclass, field

import numpy as np

from ..core.grid_ops import interpolate_value
from ..errors import InputError
from ..io import grid_writer as gw
from ..io.numbers import format_g
from ..numerics import REAL
from ..processes import channels as channel_flow
from ..processes.base import Process, StepTime
from ..landformDynamics.process import LandformDynamics, landform_on
from ..highEnergyEvents.coastal import CoastalEvents, events_on
from ..paleoEnvironment.process import PaleoEnvironment, environment_on
from ..carbonatePlatform.process import CarbonatePlatform
from ..carbonatePlatform.settings import platform_on
from ..paleoEnvironment.aeolian import Aeolian, aeolian_on
from ..processes.cementation import cement_columns, cementation_on
from ..processes.dispersion import disperse_by_waves, disperse_sediment
from ..processes.growth import (clastic_thickness, grow_sediment,
                                growth_uses_clarity, turbidity_map)
from ..processes.hillslope import diffuse_hillslopes, hillslope_on
from ..processes.karst import dissolve_exposed, karst_on
from ..processes.organic import bottom_oxygen, buried_carbon, organic_on
from ..processes.pelagic import pelagic_on, rain_pelagic
from ..processes.sheet_flow import erode_by_stream_power, move_by_sheet_flow
from ..processes.slope_failure import (SlopeFailureTotals, fail_slopes,
                                       slope_failure_on)
from ..processes.tides import TideTotals, move_by_tides, tides_on
from ..processes.wave_currents import (move_by_wave_currents,
                                       wave_current_drive, wave_current_map)
from ..processes.waves import simulate_waves
from ..processes.wave_fronts import simulate_wave_fronts
from ..processes.wave_drift import drift_sediment


def mean_sea_level(curve, begin, end):
    """Mean sea level over a time span (0 without a sea-level curve)"""
    return REAL((interpolate_value(curve, begin, 0.0) +
                 interpolate_value(curve, end, 0.0)) / REAL(2.0))


def _first_nonfinite(g):
    """(ix, iy) of the first value that is not finite (in the order of the
    nodes), None if all are"""
    bad = ~np.isfinite(g.ravel(order='F'))
    if not bad.any():
        return None
    i = int(np.argmax(bad))
    return i % g.shape[0], i // g.shape[0]


def _ncols(m):
    m = np.asarray(m)
    return m.shape[1] if m.ndim == 2 else 0


def _nrows(m):
    m = np.asarray(m)
    return m.shape[0] if m.ndim == 2 else 0


# Channels

@dataclass
class ChannelRun:
    """What a channel group keeps from one step to the next"""
    events: int = 1              # flow events in this step
    event_time: REAL = REAL(0)   # ka since the first step
    paths: list = field(default_factory=list)   # node paths of the channels
    loads: list = field(default_factory=list)   # load taken up by rework


class ChannelShared:
    """What the channel refill and flow share"""

    def __init__(self, ngroups):
        self.started = False
        self.runs = [ChannelRun() for _ in range(ngroups)]


class ChannelRefill(Process):
    name = 'channels'

    def __init__(self, cfg, shared, log=sys.stderr):
        super().__init__(cfg, log)
        self.shared = shared

    def run(self, t, s) -> bool:
        sh = self.shared
        if not sh.started:  # first step: nothing held yet
            sh.started = True
            return True
        curve = self.cfg.time.sealevel_curve
        channel_flow.refill_channels(
            s.top, s.columns, s.cellside, t.begin, t.limit,
            interpolate_value(curve, t.begin), interpolate_value(curve,
                                                                 t.limit),
            self.cfg.channels, sh.runs)
        return True


class ChannelFlow(Process):
    name = 'channels'

    def __init__(self, cfg, shared, log=sys.stderr):
        super().__init__(cfg, log)
        self.shared = shared

    def describe(self):
        for i, g in enumerate(self.cfg.channels):
            self.say(f'  channel group {i + 1}: factor {format_g(g.factor)}, '
                     f'rework factor {format_g(g.rework_factor)}, event '
                     f'period {format_g(g.event_period)} ka, event duration '
                     f'{format_g(g.event_duration)} s, '
                     f'{_ncols(g.sources)} source(s)')

    def run(self, t, s) -> bool:
        groups = self.cfg.channels
        runs = self.shared.runs
        for g, r in zip(groups, runs):
            per = REAL(g.event_period)
            if per <= 0 or g.event_duration <= 0:
                continue
            num0 = int(r.event_time / per)
            r.event_time = REAL(r.event_time + t.duration)
            r.events = int(r.event_time / per) - num0
        curve = self.cfg.time.sealevel_curve
        if not channel_flow.simulate_channels(
                s.top, s.columns, s.cellside, t.begin, t.end, curve, groups,
                runs, self.log):
            return self.failed(t)
        channel_flow.rework_channels(
            s.top, s.columns, s.cellside, t.begin, t.limit,
            interpolate_value(curve, t.begin), interpolate_value(curve,
                                                                 t.limit),
            groups, runs)
        return True


def _check_channels(cfg, nx, ny, cellside, ndiam):
    for i, g in enumerate(cfg.channels):
        gid = f'[[channel]] {i + 1}'
        nvalues = _nrows(g.sources)
        if _ncols(g.sources) > 0 and nvalues != 3 + ndiam:
            raise InputError(f'{gid}: each source has {nvalues} values; it '
                             'needs x, y, water discharge and one rate for '
                             f'each of the {ndiam} sediments')
        if (g.event_period <= 0) != (g.event_duration <= 0):
            raise InputError(
                f'{gid}: event_period and event_duration must both be above '
                '0 (unsteady flow) or both 0 (steady flow)')
        for isrc in range(_ncols(g.sources)):
            x = REAL(g.sources[0, isrc])
            y = REAL(g.sources[1, isrc])
            if (x < 0 or y < 0 or x / cellside >= nx - 1 or
                    y / cellside >= ny - 1):
                raise InputError(f'{gid}: source {isrc + 1} '
                                 f'({format_g(x)}, {format_g(y)}) is outside '
                                 'the grid')


# Waves

class Waves(Process):
    name = 'waves'

    def describe(self):
        for i, g in enumerate(self.cfg.waves):
            self.say(f'  wave group {i + 1}: factor {format_g(g.factor)}, '
                     f'{_ncols(g.sources)} source(s)')
        wf = self.cfg.wave_fronts
        if wf.on:
            self.say('  wave fronts (Huygens): ' +
                     (f'shortest paths over {wf.neighbours} neighbours'
                      if wf.neighbours else 'fast marching') + ', '
                     'friction ' + (format_g(wf.friction) if wf.friction > 0
                                    else 'Swart (1974)') +
                     f', breaking {format_g(wf.breaking)}, onshore '
                     f'efficiency {format_g(wf.onshore_efficiency)}')

    def report_totals(self):
        if self.cfg.wave_fronts.onshore_efficiency > 0:
            self.say('  onshore drift carried '
                     f'{getattr(self, "drift_lost", 0.0) * 1e-9:g} km3 out '
                     'over the grid edges')

    def run(self, t, s) -> bool:
        out = s.output
        shape = s.top.shape
        # The maps are made in the first step (and written with the initial
        # state, unless carried from the result continued from), then reset
        if not s.wave_energy.size:
            s.wave_energy = np.zeros(shape, REAL)
            if 'WAVE_ERG_MAP' not in s.carried:
                gw.write_grid(out, 'WAVE_ERG_MAP', s.wave_energy)
        else:
            s.wave_energy.fill(0)
        if not s.wave_energy_x.size or not s.wave_energy_y.size:
            s.wave_energy_x = np.zeros(shape, REAL)
            s.wave_energy_y = np.zeros(shape, REAL)
            if 'WAVE_ERGVX_MAP' not in s.carried:
                gw.write_grid(out, 'WAVE_ERGVX_MAP', s.wave_energy_x)
            if 'WAVE_ERGVY_MAP' not in s.carried:
                gw.write_grid(out, 'WAVE_ERGVY_MAP', s.wave_energy_y)
        else:
            s.wave_energy_x.fill(0)
            s.wave_energy_y.fill(0)
        wf = self.cfg.wave_fronts
        if wf.on:
            return self.run_fronts(t, s)
        if not simulate_waves(s.top, s.cellside, t.begin, t.end,
                              self.cfg.time.sealevel_curve, self.cfg.waves,
                              s.wave_energy, s.wave_energy_x,
                              s.wave_energy_y, self.log):
            return self.failed(t)
        disperse_by_waves(s.top, s.columns, s.cellside, t.begin, t.end,
                          self.cfg.time.sealevel_curve,
                          REAL(self.cfg.wave_sed_factor),
                          s.wave_energy * REAL(0.01), s.stability)
        return True


    def run_fronts(self, t, s) -> bool:
        """[wave_fronts]: the waves by the Huygens principle, the wave
        dispersion of the dissipated power (W/m2) and the onshore drift"""
        cfg = self.cfg
        wf = cfg.wave_fronts
        if wf.roughness < 0:  # Nikuradse: 2.5 x the grain diameter
            d = np.asarray(cfg.diameters, float)
            wf.roughness = REAL(2.5e-3 * d.mean()) if d.size else REAL(1e-3)
        if not s.wave_height.size:
            s.wave_height = np.zeros(s.top.shape, REAL)
        ok, fields = simulate_wave_fronts(
            s.top, s.cellside, t.begin, t.end, cfg.time.sealevel_curve,
            cfg.waves, wf, s.wave_energy, s.wave_energy_x, s.wave_energy_y,
            s.wave_height)
        if not ok:
            print('WAVE module: a wave group has no sources', file=self.log)
            return self.failed(t)
        disperse_by_waves(s.top, s.columns, s.cellside, t.begin, t.end,
                          cfg.time.sealevel_curve, REAL(cfg.wave_sed_factor),
                          s.wave_energy * REAL(0.01), s.stability)
        if wf.onshore_efficiency > 0:
            sea = mean_sea_level(cfg.time.sealevel_curve, t.begin, t.end)
            self.drift_lost = getattr(self, 'drift_lost', 0.0) + \
                drift_sediment(s.top, s.columns, s.cellside, t.begin, t.end,
                               sea, fields, wf.onshore_efficiency,
                               fields['period'], cfg.diameters)
        return True


class WaveCurrents(Process):
    name = 'wave currents'

    def __init__(self, cfg, log=sys.stderr):
        super().__init__(cfg, log)
        self.lost = 0.0
        self.gained = 0.0

    def describe(self):
        c = self.cfg.wave_currents
        self.say(f'  wave currents: factor {format_g(c.factor)}, sediment '
                 f'factor {format_g(c.sed_factor)}, surf zone depth '
                 f'{format_g(c.max_depth)} m')

    def run(self, t, s) -> bool:
        c = self.cfg.wave_currents
        sea = mean_sea_level(self.cfg.time.sealevel_curve, t.begin, t.end)
        if not s.current_x.size:  # first step: written like the wave maps
            s.current_x = np.zeros(s.top.shape, REAL)
            s.current_y = np.zeros(s.top.shape, REAL)
            if 'WAVE_CUR_VX_MAP' not in s.carried:
                gw.write_grid(s.output, 'WAVE_CUR_VX_MAP', s.current_x)
            if 'WAVE_CUR_VY_MAP' not in s.carried:
                gw.write_grid(s.output, 'WAVE_CUR_VY_MAP', s.current_y)
        drivex, drivey = wave_current_drive(s.top, sea, c.factor,
                                            s.wave_energy_x, s.wave_energy_y)
        bad = _first_nonfinite(drivex) or _first_nonfinite(drivey)
        if bad:
            return self.not_number(t, 'current', *bad)
        s.current_x, s.current_y = wave_current_map(s.top, sea, c.max_depth,
                                                    drivex, drivey)
        lost, gained = move_by_wave_currents(
            s.top, s.columns, s.cellside, t.begin, t.end, sea, c.max_depth,
            c.sed_factor, drivex, drivey)
        self.lost += lost
        self.gained += gained
        return True

    def report_totals(self):
        self.say(f'  wave currents carried {self.lost * 1e-9:g} km3 out over '
                 f'the grid edges and brought {self.gained * 1e-9:g} km3 in')


# Dispersion

class Dispersion(Process):
    name = 'dispersion'

    def describe(self):
        for i, g in enumerate(self.cfg.dispersion):
            self.say(f'  dispersion group {i + 1}: factor '
                     f'{format_g(g.factor)}, {len(g.level_curve)} level '
                     'curve point(s)')

    def run(self, t, s) -> bool:
        disperse_sediment(s.top, s.columns, s.cellside, t.begin, t.end,
                          self.cfg.time.sealevel_curve, self.cfg.dispersion,
                          s.stability)
        return True


# Sheet flow and stream power

class SheetFlow(Process):
    name = 'sheet flow'

    def __init__(self, cfg, log=sys.stderr):
        super().__init__(cfg, log)
        self.lost = 0.0
        self.to_sea = 0.0

    def describe(self):
        for i, g in enumerate(self.cfg.sheet_flow):
            self.say(f'  sheet flow group {i + 1}: factor '
                     f'{format_g(g.factor)} m3/s')

    def run(self, t, s) -> bool:
        cfg = self.cfg
        sea = mean_sea_level(cfg.time.sealevel_curve, t.begin, t.end)
        if not s.sheet_discharge.size:  # first step: initial state
            s.sheet_discharge = np.zeros(s.top.shape, REAL)
            s.sheet_depth = np.zeros(s.top.shape, REAL)
            if 'SFLOW_DISCHARGE_MAP' not in s.carried:
                gw.write_grid(s.output, 'SFLOW_DISCHARGE_MAP',
                              s.sheet_discharge)
            if 'SFLOW_DEPTH_MAP' not in s.carried:
                gw.write_grid(s.output, 'SFLOW_DEPTH_MAP', s.sheet_depth)
        q, d, lost, to_sea = move_by_sheet_flow(
            s.top, s.columns, s.cellside, t.begin, t.end, sea, s.diameters,
            cfg.sheet_flow, cfg.sheet_flow_sed_factor,
            cfg.sheet_flow_plume_length, s.stability)
        s.sheet_discharge[...] = q
        s.sheet_depth[...] = d
        self.lost += lost
        self.to_sea += to_sea
        bad = _first_nonfinite(s.sheet_discharge) or \
            _first_nonfinite(s.sheet_depth)
        if bad:
            return self.not_number(t, 'flow', *bad)
        return True

    def report_totals(self):
        self.say(f'  sheet flow brought {self.to_sea * 1e-9:g} km3 to the sea '
                 f'and carried {self.lost * 1e-9:g} km3 out over the grid '
                 'edges')


class StreamPower(Process):
    name = 'stream power'

    def __init__(self, cfg, log=sys.stderr):
        super().__init__(cfg, log)
        self.lost = 0.0
        self.to_sea = 0.0
        self.discharge = None

    def describe(self):
        p = self.cfg.stream_power
        g = format_g
        self.say(f'  stream power: K {g(p.k)}, m {g(p.m)}, n {g(p.n)}, runoff '
                 f'{g(p.runoff)} m/a, transport {g(p.transport)}, sediment '
                 f'erodibility x {g(p.sed_k)}, plume {g(p.plume_length)} m')
        if p.rain_gradient != 0 or p.windward != 0:
            self.say(f'  orographic rain: gradient {g(p.rain_gradient)} per '
                     f'km, wind from {g(p.wind_azimuth)} degrees, windward '
                     f'factor {g(p.windward)}')

    def run(self, t, s) -> bool:
        sea = mean_sea_level(self.cfg.time.sealevel_curve, t.begin, t.end)
        self.discharge, lost, to_sea = erode_by_stream_power(
            s.top, s.columns, s.cellside, t.begin, t.end, sea, s.diameters,
            self.cfg.stream_power,
            s.rock_erodibility if s.rock_erodibility.size else None,
            s.stability)
        self.lost += lost
        self.to_sea += to_sea
        bad = _first_nonfinite(self.discharge)
        if bad:
            return self.not_number(t, 'discharge', *bad)
        return True

    def report_totals(self):
        self.say(f'  stream power brought {self.to_sea * 1e-9:g} km3 to the '
                 f'sea and carried {self.lost * 1e-9:g} km3 out over the grid '
                 'edges')


# Hillslope diffusion

class Hillslope(Process):
    name = 'hillslope'

    def __init__(self, cfg, log=sys.stderr):
        super().__init__(cfg, log)
        self.moved = 0.0
        self.to_sea = 0.0

    def describe(self):
        h = self.cfg.hillslope
        text = f'  hillslope: diffusivity {format_g(h.diffusivity)} m2/ka'
        if h.critical_slope > 0:
            text += f', critical slope {format_g(h.critical_slope)}'
        self.say(text)

    def run(self, t, s) -> bool:
        sea = mean_sea_level(self.cfg.time.sealevel_curve, t.begin, t.end)
        moved, to_sea = diffuse_hillslopes(s.top, s.columns, s.cellside,
                                           t.duration, sea,
                                           self.cfg.hillslope, s.stability)
        self.moved += moved
        self.to_sea += to_sea
        return True

    def report_totals(self):
        self.say(f'  hillslope moved {self.moved * 1e-9:g} km3, '
                 f'{self.to_sea * 1e-9:g} km3 of it into the sea')


# Tides

class Tides(Process):
    name = 'tides'

    def __init__(self, cfg, log=sys.stderr):
        super().__init__(cfg, log)
        self.totals = TideTotals()

    def describe(self):
        d = self.cfg.tide
        g = format_g
        text = (f'  tides: range {g(d.range)} m, period {g(d.period)} h, '
                f'erosion factor {g(d.factor)} m/ka, critical velocity ' +
                ' '.join(g(u) for u in d.critical_velocity) +
                f' m/s, open sea below {g(d.open_depth)} m, excursion '
                f'{g(d.excursion)} m')
        if len(d.time_curve):
            text += ', range times the time curve'
        self.say(text)

    def run(self, t, s) -> bool:
        sea = mean_sea_level(self.cfg.time.sealevel_curve, t.begin, t.end)
        first = not s.tide_velocity.size
        s.tide_velocity = move_by_tides(s.top, s.columns, s.cellside,
                                        t.begin, t.end, sea, s.diameters,
                                        self.cfg.tide, self.totals,
                                        s.stability)
        if first:  # first step: written as initial state too
            gw.write_grid(s.output, 'TIDE_VELOCITY_MAP', s.tide_velocity)
        bad = _first_nonfinite(s.top)
        if bad:
            return self.not_number(t, 'surface', *bad)
        return True

    def report_totals(self):
        self.say(f'  tides took up {self.totals.eroded * 1e-9:g} km3 and '
                 'laid it down where the water is quiet')


def _check_tides(d, nsed):
    ok = d.critical_velocity.size == nsed and d.factor >= 0 and \
        d.period > 0 and d.open_depth >= 0 and d.excursion > 0 and \
        all(u > 0 for u in d.critical_velocity)
    if not ok:
        raise InputError(f'[tide]: critical_velocity needs one value above 0 '
                         f'per sediment ({nsed}); factor and open_depth must '
                         'be 0 or more, period and excursion above 0')


# Pelagic rain

class Pelagic(Process):
    name = 'pelagic'

    def __init__(self, cfg, log=sys.stderr):
        super().__init__(cfg, log)
        self.step = -1
        self.rained = 0.0

    def describe(self):
        p = self.cfg.pelagic
        g = format_g
        text = (f'  pelagic rain: {g(p.rate)} m/ka, hemipelagic '
                f'{g(p.hemipelagic)} m/ka at the shore over '
                f'{g(p.shore_length)} m; from {g(p.min_depth)} m, full below '
                f'{g(p.full_depth)} m')
        if p.ccd > 0:
            lyso = p.lysocline if p.lysocline > 0 else p.ccd
            text += (f'; carbonate dissolved below {g(lyso)} m, none below '
                     f'{g(p.ccd)} m')
        if len(p.time_curve):
            text += ', rates times the time curve'
        self.say(text)

    def run(self, t, s) -> bool:
        if not s.pelagic.size:  # first step: initial state
            s.pelagic = np.zeros(s.top.shape, REAL)
            gw.write_grid(s.output, 'PELAGIC_MAP', s.pelagic)
        if t.step != self.step:  # the map holds the whole step
            s.pelagic = np.zeros(s.top.shape, REAL)
            self.step = t.step
        sea = mean_sea_level(self.cfg.time.sealevel_curve, t.begin, t.end)
        self.rained += rain_pelagic(
            s.top, s.columns, s.cellside, REAL(REAL(0.5) * (t.begin + t.end)),
            REAL(t.end - t.begin), sea, self.cfg.pelagic, s.pelagic)
        bad = _first_nonfinite(s.pelagic)
        if bad:
            return self.not_number(t, 'rain', *bad)
        return True

    def report_totals(self):
        self.say(f'  pelagic rain laid down {self.rained * 1e-9:g} km3')


def _check_pelagic(p, nsed):
    ok = p.rate >= 0 and p.hemipelagic >= 0 and p.shore_length > 0 and \
        p.min_depth >= 0 and p.full_depth >= p.min_depth and p.ccd >= 0 and \
        p.lysocline >= 0 and p.composition.size == nsed and \
        (not p.hemipelagic_composition.size or
         p.hemipelagic_composition.size == nsed)
    for x in p.carbonate:
        ok = ok and x == REAL(int(x)) and 1 <= x <= nsed
    if not ok:
        raise InputError('[pelagic]: composition (and hemipelagic_composition) '
                         f'need one value per sediment ({nsed}), carbonate '
                         f'sediment numbers 1 to {nsed}; rate, hemipelagic, '
                         'min_depth, lysocline and ccd must be 0 or more, '
                         'shore_length above 0, full_depth at least '
                         'min_depth')


# Organic matter

class Organic(Process):
    name = 'organic'

    def __init__(self, cfg, log=sys.stderr):
        super().__init__(cfg, log)
        self.step = -1
        self.before = None  # surface at the start of the (sub-)step
        self.carbon = None  # carbon buried in the step (g/m2)
        self.deposit = None  # deposit of the step (m)
        self.buried = 0.0  # organic carbon buried (g)

    def describe(self):
        o = self.cfg.organic
        g = format_g
        text = (f'  organic matter: productivity {g(o.productivity)} gC/m2/a' +
                ('' if o.productivity_map is None else ' times the map') +
                ('' if not len(o.time_curve) else ' times the time curve') +
                f'; oxic burial {g(o.burial_max)} S2/(S2 + '
                f'{g(o.burial_rate)}2) (S cm/ka), anoxic at least '
                f'{g(o.anoxic_efficiency)}')
        if o.omz_bottom > o.omz_top:
            text += (f'; oxygen minimum zone {g(o.omz_top)}-'
                     f'{g(o.omz_bottom)} m')
        if o.stagnant_depth > 0:
            text += (f'; anoxic below {g(o.stagnant_depth)} m of trapped '
                     'water')
        text += f'; dry density {g(o.dry_density)} kg/m3'
        self.say(text)

    def prepare(self, t, s):
        self.before = s.top.copy()  # the deposit is measured from here

    def run(self, t, s) -> bool:
        o = self.cfg.organic
        if not s.toc.size:  # first step: initial state
            s.toc = np.zeros(s.top.shape, REAL)
            s.oxygen = np.ones(s.top.shape, REAL)
            gw.write_grid(s.output, 'TOC_MAP', s.toc)
            gw.write_grid(s.output, 'OXYGEN_MAP', s.oxygen)
        if t.step != self.step:  # the maps hold the whole step
            self.carbon = np.zeros(s.top.shape, REAL)
            self.deposit = np.zeros(s.top.shape, REAL)
            self.step = t.step
        sea = mean_sea_level(self.cfg.time.sealevel_curve, t.begin, t.end)
        s.oxygen = bottom_oxygen(s.top, sea, o)
        dz = (s.top - self.before).astype(REAL)
        dz[~(dz > 0)] = REAL(0.0)
        before = float(self.carbon.astype(np.float64).sum())
        buried_carbon(s.top, dz, s.oxygen, REAL(REAL(0.5) *
                                                (t.begin + t.end)),
                      REAL(t.end - t.begin), sea, o, self.carbon)
        cs = float(REAL(s.cellside))
        self.buried += (float(self.carbon.astype(np.float64).sum()) -
                        before) * cs * cs
        self.deposit += dz
        dry = float(REAL(o.dry_density)) * 1000.0  # g/m3
        c = self.carbon.astype(np.float64)
        m = dry * self.deposit.astype(np.float64)
        toc = np.zeros(s.top.shape, REAL)
        pos = m > 0
        toc[pos] = (100.0 * c[pos] / (m[pos] + c[pos])).astype(REAL)
        s.toc = toc
        bad = _first_nonfinite(s.toc)
        if bad:
            return self.not_number(t, 'organic carbon', *bad)
        return True

    def report_totals(self):
        self.say(f'  organic carbon buried {self.buried * 1e-12:g} Mt')


def _check_organic(o):
    ok = o.productivity >= 0 and o.burial_max >= 0 and o.burial_max <= 1 \
        and o.burial_rate > 0 and o.anoxic_efficiency >= 0 and \
        o.anoxic_efficiency <= 1 and o.omz_top >= 0 and o.omz_bottom >= 0 \
        and o.stagnant_depth >= 0 and o.dry_density > 0
    if not ok:
        raise InputError('[organic]: productivity, omz_top, omz_bottom and '
                         'stagnant_depth must be 0 or more, burial_max and '
                         'anoxic_efficiency 0 to 1, burial_rate and '
                         'dry_density above 0')


# Karst

class Karst(Process):
    name = 'karst'

    def __init__(self, cfg, log=sys.stderr):
        super().__init__(cfg, log)
        self.step = -1
        self.dissolved = 0.0

    def describe(self):
        k = self.cfg.karst
        g = format_g
        text = ('  karst: soluble sediment ' +
                ' '.join(str(int(x)) for x in k.soluble) +
                f' dissolved at {g(k.rate)} m/ka above the sea, sealed by '
                f'{g(k.cover)} m of insoluble cover')
        if len(k.time_curve):
            text += ', rate times the time curve'
        self.say(text)

    def run(self, t, s) -> bool:
        if not s.karst.size:  # first step: initial state
            s.exposure = np.zeros(s.top.shape, REAL)
            s.karst = np.zeros(s.top.shape, REAL)
            gw.write_grid(s.output, 'EXPOSURE_MAP', s.exposure)
            gw.write_grid(s.output, 'KARST_MAP', s.karst)
        if t.step != self.step:  # the maps hold the whole step
            s.exposure = np.zeros(s.top.shape, REAL)
            s.karst = np.zeros(s.top.shape, REAL)
            self.step = t.step
        self.dissolved += dissolve_exposed(
            s.top, s.columns, s.cellside, t.begin, t.end,
            self.cfg.time.sealevel_curve, self.cfg.karst, s.exposure,
            s.karst)
        bad = _first_nonfinite(s.karst)
        if bad:
            return self.not_number(t, 'dissolution', *bad)
        return True

    def report_totals(self):
        self.say(f'  karst dissolved {self.dissolved * 1e-9:g} km3 (lost in '
                 'solution)')


# Cementation

class Cementation(Process):
    name = 'cementation'

    def __init__(self, cfg, log=sys.stderr):
        super().__init__(cfg, log)
        self.step = -1
        self.cemented = 0.0

    def describe(self):
        c = self.cfg.cementation
        g = format_g
        text = '  cementation: sediment' + ''.join(
            f' {int(a)} -> {int(b)}' for a, b in zip(c.from_, c.to))
        text += (f'; marine {g(c.marine_rate)} /ka in the top '
                 f'{g(c.marine_depth)} m under at most '
                 f'{g(c.marine_max_depth)} m of water, meteoric '
                 f'{g(c.meteoric_rate)} /ka in the top '
                 f'{g(c.meteoric_depth)} m above the sea')
        if len(c.time_curve):
            text += ', rates times the time curve'
        self.say(text)

    def run(self, t, s) -> bool:
        if not s.cement.size:  # first step: initial state
            s.cement = np.zeros(s.top.shape, REAL)
            gw.write_grid(s.output, 'CEMENT_MAP', s.cement)
        if t.step != self.step:  # the map holds the whole step
            s.cement = np.zeros(s.top.shape, REAL)
            self.step = t.step
        self.cemented += cement_columns(
            s.top, s.columns, s.cellside, t.begin, t.end,
            self.cfg.time.sealevel_curve, self.cfg.cementation, s.cement)
        bad = _first_nonfinite(s.cement)
        if bad:
            return self.not_number(t, 'cementation', *bad)
        return True

    def report_totals(self):
        self.say(f'  cementation turned {self.cemented * 1e-9:g} km3 of '
                 'sediment into cemented sediment')


def _check_cementation(c, nsed):
    ok = len(c.from_) > 0 and len(c.from_) == len(c.to)
    k = 0
    while ok and k < len(c.from_):
        a, b = c.from_[k], c.to[k]
        ok = a == REAL(int(a)) and b == REAL(int(b)) and 1 <= a <= nsed \
            and 1 <= b <= nsed and a != b
        j = 0
        while ok and j < len(c.from_):
            ok = c.from_[j] != b and (j == k or c.from_[j] != a)
            j += 1
        k += 1
    if not ok:
        raise InputError(f'[cementation]: from and to must list as many '
                         f'sediment numbers 1 to {nsed}, each from once, no '
                         'to also in from')
    if not (c.marine_rate >= 0 and c.meteoric_rate >= 0 and
            c.marine_depth >= 0 and c.marine_max_depth >= 0 and
            c.meteoric_depth >= 0):
        raise InputError('[cementation]: rates and depths must be 0 or more')


def _check_karst(k, nsed):
    ok = k.soluble.size > 0 and k.cover >= 0
    for x in k.soluble:
        ok = ok and x == REAL(int(x)) and 1 <= x <= nsed
    if not ok:
        raise InputError(f'[karst]: soluble must list sediment numbers 1 to '
                         f'{nsed}, cover must be 0 or more')


# Slope failure

class SlopeFailure(Process):
    name = 'slope failure'

    def __init__(self, cfg, log=sys.stderr):
        super().__init__(cfg, log)
        self.step = -1
        self.totals = SlopeFailureTotals()

    def describe(self):
        f = self.cfg.slope_failure
        g = format_g
        text = ('  slope failure: critical angle ' +
                ' '.join(g(a) for a in f.critical_angle) +
                f' degrees, runout angle {g(f.runout_angle)} degrees')
        if f.fine_diameter > 0:
            text += (f', grains finer than {g(f.fine_diameter)} mm run on '
                     f'to {g(f.turbidite_angle)} degrees')
        if f.bedrock:
            text += ', the basement fails too'
        if f.submarine_only:
            text += ', under the sea only'
        if f.failure_depth > 0:
            text += (f', angle of the top {g(f.failure_depth)} m of the '
                     'column')
        self.say(text)

    def run(self, t, s) -> bool:
        if not s.slope_failure.size:  # first step: initial state
            s.slope_failure = np.zeros(s.top.shape, REAL)
            gw.write_grid(s.output, 'SLOPE_FAILURE_MAP', s.slope_failure)
        if t.step != self.step:  # the map holds the whole step
            s.slope_failure = np.zeros(s.top.shape, REAL)
            self.step = t.step
        sea = mean_sea_level(self.cfg.time.sealevel_curve, t.begin, t.end)
        fail_slopes(s.top, s.columns, s.cellside, sea, s.diameters,
                    self.cfg.slope_failure, s.slope_failure, self.totals,
                    s.stability)
        bad = _first_nonfinite(s.slope_failure)
        if bad:
            return self.not_number(t, 'failure', *bad)
        return True

    def report_totals(self):
        tot = self.totals
        self.say(f'  slope failure moved {tot.failed * 1e-9:g} km3 in '
                 f'{int(tot.events)} node failures, '
                 f'{tot.turbidite * 1e-9:g} km3 of it carried on by '
                 'turbidity currents')
        if tot.unsettled > 0:
            self.say(f'  slope failure: {tot.unsettled} (sub-)step(s) ended '
                     'with slopes still failing (carried to the next)')


def _check_slope_failure(f, nsed):
    if f.critical_angle.size != nsed:
        raise InputError('[slope_failure]: critical_angle needs one value per '
                         f'sediment ({nsed})')
    if not all(0 < a < 90 for a in f.critical_angle):
        raise InputError('[slope_failure]: critical_angle must be above 0 and '
                         'below 90 degrees')
    if not (0 < f.runout_angle < 90) or not (0 < f.turbidite_angle < 90) or \
            f.fine_diameter < 0:
        raise InputError('[slope_failure]: runout_angle and turbidite_angle '
                         'must be above 0 and below 90 degrees, '
                         'fine_diameter 0 or more')
    if f.failure_depth < 0:
        raise InputError('[slope_failure]: failure_depth must be 0 or more')


def stream_power_on(p) -> bool:
    return p.k > 0


def _check_stream_power(p):
    if p.m < 0 or p.n <= 0 or p.runoff <= 0 or p.transport < 0 or \
            p.sed_k <= 0 or p.plume_length <= 0:
        raise InputError('[stream_power]: m must be 0 or more; n, runoff, '
                         'sediment erodibility and plume length above 0; '
                         'transport 0 or more')


# Growth

class Growth(Process):
    name = 'growth'

    def __init__(self, cfg, log=sys.stderr):
        super().__init__(cfg, log)
        self.clarity = growth_uses_clarity(cfg.growth, cfg.fuzzy_sets,
                                           cfg.fuzzy_rules)
        self.clastic_before = None

    def describe(self):
        for i, g in enumerate(self.cfg.growth):
            self.say(f'  growth group {i + 1}: factor {format_g(g.factor)}, '
                     f'sediment {format_g(g.sed_id)}' +
                     (f', factory {g.factory}' if g.factory else '') +
                     '; curve points: time '
                     f'{len(g.time_curve)}, level {len(g.level_curve)}, '
                     f'energy {len(g.energy_curve)}, clarity '
                     f'{len(g.clarity_curve)}')
        for i in sorted({g for g, _, _ in self.cfg.fuzzy_rules}):
            n = sum(1 for g, _, _ in self.cfg.fuzzy_rules if g == i)
            self.say(f'  growth group {i + 1}: rate from {n} fuzzy rule(s)')

    def prepare(self, t, s):
        if self.clarity:  # sediment not grown at the start of the step
            nx, ny = s.top.shape
            self.clastic_before = clastic_thickness(s.columns,
                                                    self.cfg.growth, nx, ny)

    def run(self, t, s) -> bool:
        cfg = self.cfg
        if self.clarity:
            if not s.turbidity.size and 'TURBIDITY_MAP' not in s.carried:
                gw.write_grid(s.output, 'TURBIDITY_MAP',
                              np.zeros(s.top.shape, REAL))
            sea = mean_sea_level(cfg.time.sealevel_curve, t.begin, t.end)
            s.turbidity = turbidity_map(s.columns, cfg.growth, s.top, sea,
                                        self.clastic_before, t.duration)
        fuzzy = ((cfg.fuzzy_sets, cfg.fuzzy_rules, s.cellside)
                 if cfg.fuzzy_rules else None)
        if not grow_sediment(s.top, s.columns, t.begin, t.end,
                             cfg.time.sealevel_curve, cfg.growth,
                             s.wave_energy, s.turbidity, s.stability,
                             fuzzy):
            return self.failed(t)
        return True


def _check_growth(cfg, ndiam):
    for i, g in enumerate(cfg.growth):
        sid = REAL(g.sed_id)
        if int(sid + REAL(0.5)) < 1 or sid > ndiam:
            raise InputError(f'[[growth]] {i + 1}: sed_id ({format_g(sid)}) '
                             f'must be a sediment, 1 to {ndiam}')


def _check_environment(cfg, ndiam, shape, cellside):
    es = cfg.environment
    for q in es.producers:
        if not 1 <= q.sediment <= ndiam:
            raise InputError(f'[[paleoEnvironment.producer]] {q.name}: '
                             f'sediment ({q.sediment}) must be a sediment, '
                             f'1 to {ndiam}')
        if 'wave_energy' in q.factors and not cfg.waves:
            raise InputError(f'[[paleoEnvironment.producer]] {q.name}: '
                             'wave_energy needs [[wave]] groups')
    if not 0 <= es.lime_mud_sediment <= ndiam:
        raise InputError(f'[paleoEnvironment]: lime_mud_sediment '
                         f'({es.lime_mud_sediment}) must be 0 or a '
                         f'sediment, 1 to {ndiam}')
    for q in es.producers:
        if len(q.suspended_harm) not in (0, 1, ndiam):
            raise InputError(f'[[paleoEnvironment.producer]] {q.name}: '
                             f'suspended_harm needs one value or {ndiam}, '
                             'one for each sediment')
        if 'oxygen' in q.factors and not organic_on(cfg):
            raise InputError(f'[[paleoEnvironment.producer]] {q.name}: '
                             'oxygen needs [organic]')
    sp = es.suspension
    if sp is not None and len(sp.settling_velocity) != ndiam:
        raise InputError('[paleoEnvironment.suspension]: settling_velocity '
                         f'and critical_velocity need {ndiam} values, one '
                         'for each sediment')
    if sp is not None and sp.carry_lime_mud and \
            sp.settling_velocity[es.lime_mud_sediment - 1] <= 0:
        raise InputError('[paleoEnvironment.suspension]: carry_lime_mud '
                         'needs a settling_velocity for the lime mud '
                         f'(sediment {es.lime_mud_sediment})')
    for k, f in enumerate(es.inflows):
        where = f'[[paleoEnvironment.inflow]] {k + 1}'
        if f.sediment_supply and len(f.sediment_supply) != ndiam:
            raise InputError(f'{where}: sediment_supply needs {ndiam} '
                             'values, one for each sediment')
        if f.sediment_supply and sp is None:
            raise InputError(f'{where}: sediment_supply needs '
                             '[paleoEnvironment.suspension]')
        if sp is not None and any(a > 0 and v <= 0 for a, v in zip(
                f.sediment_supply, sp.settling_velocity)):
            raise InputError(f'{where}: a sediment it supplies has no '
                             'settling_velocity')
        nx, ny = shape
        if not (0 <= f.x <= (nx - 1) * cellside and
                0 <= f.y <= (ny - 1) * cellside):
            raise InputError(f'{where}: x, y must be inside the grid (0 to '
                             f'{(nx - 1) * cellside:g} and 0 to '
                             f'{(ny - 1) * cellside:g} m)')


def _count_active(groups):
    return sum(1 for g in groups if g.factor != 0)


def make_transport(cfg, state, log=sys.stderr) -> list[Process]:
    """The transport processes of a run, in the order they run. Raises
    InputError."""
    nx, ny = state.top.shape
    ndiam = len(state.diameters)
    _check_growth(cfg, ndiam)
    if environment_on(cfg.environment):
        _check_environment(cfg, ndiam, (nx, ny), float(state.cellside))
    if platform_on(cfg.platform):
        for f in cfg.platform.factories:
            for k in ('sediment', 'transported_sediment'):
                if not 1 <= getattr(f, k) <= ndiam:
                    raise InputError(f'[[carbonatePlatform.factory]] '
                                     f'{f.name}: {k} ({getattr(f, k)}) '
                                     f'must be a sediment, 1 to {ndiam}')
        k = cfg.platform.soil_sediment
        if k is not None and not 1 <= k <= ndiam:
            raise InputError(f'[carbonatePlatform]: soil_sediment ({k}) must '
                             f'be a sediment, 1 to {ndiam}')
        if not cfg.waves and (cfg.platform.occupancy == 'wave_energy' or any(
                f.wave_energy is not None for f in cfg.platform.factories)):
            raise InputError('[carbonatePlatform]: wave_energy needs [[wave]] '
                             'groups')
    _check_channels(cfg, nx, ny, state.cellside, ndiam)
    if stream_power_on(cfg.stream_power):
        _check_stream_power(cfg.stream_power)
    if slope_failure_on(cfg.slope_failure):
        _check_slope_failure(cfg.slope_failure, ndiam)
    if cfg.karst.rate < 0:
        raise InputError('[karst]: rate must be 0 or more')
    if karst_on(cfg.karst):
        _check_karst(cfg.karst, ndiam)
    c = cfg.cementation
    if c.marine_rate < 0 or c.meteoric_rate < 0 or cementation_on(c):
        _check_cementation(c, ndiam)
    if cfg.tide.range < 0:
        raise InputError('[tide]: range must be 0 or more')
    if tides_on(cfg.tide):
        _check_tides(cfg.tide, ndiam)
    if cfg.organic.productivity < 0 or organic_on(cfg.organic):
        _check_organic(cfg.organic)
    p = cfg.pelagic
    if p.rate < 0 or p.hemipelagic < 0 or pelagic_on(p):
        _check_pelagic(p, ndiam)
    if cfg.hillslope.diffusivity < 0 or cfg.hillslope.critical_slope < 0:
        raise InputError('[hillslope]: diffusivity and critical_slope must '
                         'be 0 or more')
    if landform_on(cfg.landform) and (stream_power_on(cfg.stream_power) or
                                      hillslope_on(cfg.hillslope)):
        raise InputError('[landformDynamics] replaces [stream_power] and '
                         '[hillslope]: use one or the other')
    channels = _count_active(cfg.channels) > 0
    waves = len(cfg.waves) > 0  # also with zero factors
    out = []
    shared = None
    if events_on(cfg.events):
        out.append(CoastalEvents(cfg, log))
    if channels:
        shared = ChannelShared(len(cfg.channels))
        out.append(ChannelRefill(cfg, shared, log))
    if waves:
        out.append(Waves(cfg, log))
    if cfg.wave_currents.factor != 0:
        if waves:
            out.append(WaveCurrents(cfg, log))
        else:
            print('WARNING: [wave_currents] needs [[wave]] groups: ignored',
                  file=log)
    if _count_active(cfg.dispersion) > 0:
        out.append(Dispersion(cfg, log))
    if channels:
        out.append(ChannelFlow(cfg, shared, log))
    if _count_active(cfg.sheet_flow) > 0:
        out.append(SheetFlow(cfg, log))
    if tides_on(cfg.tide):
        out.append(Tides(cfg, log))
    if hillslope_on(cfg.hillslope):
        out.append(Hillslope(cfg, log))
    if stream_power_on(cfg.stream_power):
        out.append(StreamPower(cfg, log))
    if landform_on(cfg.landform):
        out.append(LandformDynamics(cfg, log))
    if _count_active(cfg.growth) > 0:
        out.append(Growth(cfg, log))
    if pelagic_on(cfg.pelagic):
        out.append(Pelagic(cfg, log))
    es = cfg.environment
    if environment_on(es) and (es.producers or es.fields_on):
        out.append(PaleoEnvironment(cfg, log))
    if platform_on(cfg.platform):
        out.append(CarbonatePlatform(cfg, log))
    if aeolian_on(es):
        out.append(Aeolian(cfg, log))
    if slope_failure_on(cfg.slope_failure):
        out.append(SlopeFailure(cfg, log))
    if karst_on(cfg.karst):
        out.append(Karst(cfg, log))
    if cementation_on(cfg.cementation):
        out.append(Cementation(cfg, log))
    if organic_on(cfg.organic):
        out.append(Organic(cfg, log))
    return out


__all__ = ['StepTime', 'make_transport', 'mean_sea_level']
