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
  1. waves: wave energy and the sediment the waves move
  2. wave currents
  3. dispersion: slope-driven dispersion of sediment
  4. rivers, lakes and deltas (processes/rivers.py)
  5. turbidity currents (processes/turbidity.py)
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

import math
import sys

import numpy as np

from ..config import OLD_DISPERSION_FACTOR
from ..errors import InputError
from ..io.records import Record
from ..io.numbers import format_g
from ..numerics import REAL
from ..processes import rivers
from ..processes import turbidity
from ..processes.base import Process, StepTime, move_grid
from ..landformDynamics.process import LandformDynamics, landform_on
from ..highEnergyEvents.coastal import CoastalEvents, events_on
from ..paleoEnvironment.process import PaleoEnvironment, environment_on
from ..carbonatePlatform.process import CarbonatePlatform
from ..carbonatePlatform.settings import platform_on
from ..paleoEnvironment.aeolian import Aeolian, aeolian_on
from ..processes.cementation import cement_columns, cementation_on
from ..processes.wave_base import apply_wave_base, has_wave_base
from ..processes import in_place_growth as ipg
from ..processes.slope_diffusion import diffuse_slopes, mobility_of_sizes
from ..processes.hillslope import diffuse_hillslopes, hillslope_on
from ..processes.karst import dissolve_exposed, karst_on
from ..processes.organic import bottom_oxygen, buried_carbon, organic_on
from ..processes.pelagic import pelagic_on, rain_pelagic
from ..processes.sheet_flow import erode_by_stream_power, move_by_sheet_flow
from ..processes.slope_failure import (SlopeFailureTotals, fail_slopes,
                                       slope_failure_on)
from ..processes.tides import TideTotals, move_by_tides, tides_on
from ..processes.wave_currents import (check_inflow, move_by_longshore,
                                       run_waves)
from ..processes.wave_drift import drift_sediment
from ..processes.wave_fronts import (bed_roughness, check_time_share,
                                     wave_energy, wave_sources)
from ..processes import wave_shoreface
from ..processes.wave_power import (bed_in_motion, bed_slope, carry_by_waves,
                                    median_roughness, rock_wear,
                                    sediment_constants, transport_rates,
                                    wave_power)
from ..processes.wave_shoreface import MIN_STEP, move_by_waves
from .loop import Volumes, counted, curve_mean
from .stability import GROWTH, WAVES


# Sub-steps of the waves in a step at most (wave_shoreface.MIN_STEP)
CAP = int(round(1.0 / MIN_STEP))


def mean_sea_level(curve, begin, end):
    """Mean sea level over a time span (0 without a sea-level curve): the
    exact mean of the curve (stage 7 eq. 5, model/loop.py)"""
    return REAL(curve_mean(curve, begin, end))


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


def _class_diameters(s):
    """Diameter (mm) of each grain class there is in the run"""
    return s.diameters[::s.strata.ncopy]


# Channels

def has_events(g):
    """Is the [[channel]] group one of turbidity currents rather than a
    river?"""
    return g.event_period > 0 and g.event_duration > 0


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
                '0 (turbidity currents) or both 0 (a river)')
        if g.belt_to_depth and cfg.structure.fold_layers:
            raise InputError(f'{gid}: belt_to_depth cannot be used with '
                             '[structure] fold_layers (both move the '
                             'horizons under the surface)')
        for isrc in range(_ncols(g.sources)):
            x = REAL(g.sources[0, isrc])
            y = REAL(g.sources[1, isrc])
            if (x < 0 or y < 0 or x / cellside >= nx - 1 or
                    y / cellside >= ny - 1):
                raise InputError(f'{gid}: source {isrc + 1} '
                                 f'({format_g(x)}, {format_g(y)}) is outside '
                                 'the grid')


# Rivers (stage 5)

class _Counts:
    """Volumes of the last call from running totals (m3; model/loop.py,
    eq. 6). counts() gives (in, out, moved) so far: in and out as numbers
    (all sediments together: eq. 6 is tested on their sum) or as arrays,
    one value per sediment (eq. 6 is tested for each)"""
    _last = (0.0, 0.0, 0.0)

    def counts(self):
        return 0.0, 0.0, 0.0

    def volumes(self):
        now = self.counts()
        last = self._last
        self._last = tuple(np.array(x, np.float64, copy=True)
                           if np.ndim(x) else x for x in now)
        din = np.asarray(now[0], np.float64) - np.asarray(last[0], np.float64)
        dout = np.asarray(now[1], np.float64) - \
            np.asarray(last[1], np.float64)
        moved = float(now[2]) - float(last[2])
        if not din.ndim and not dout.ndim:
            return counted(1, float(din), float(dout), moved)
        n = max(din.size, dout.size)
        v = Volumes(n)
        v.inflow[:] = din
        v.outflow[:] = dout
        v.moved = moved
        return v


def _each(x, n):
    """A running total of each sediment (None: none yet)"""
    return np.zeros(n) if x is None else np.asarray(x, np.float64)


class Rivers(_Counts, Process):
    name = 'rivers'

    def __init__(self, cfg, state, log=sys.stderr):
        super().__init__(cfg, log)
        nx, ny = state.top.shape
        # one value per sediment of the run (with [provenance] per copy)
        pore = cfg.compaction.porosity
        self.settings = rivers.settings(nx, ny, float(state.cellside),
                                        state.diameters, pore)
        self.runs = {}  # (group, source) -> rivers.SourceRun
        self.calls = 0
        self.work = None
        self.mud_lost = 0.0
        self.nsed = state.strata.nsed

    def counts(self):
        r = list(self.runs.values())
        n = self.nsed
        moved = sum(x.delivered + x.rock for x in r)
        inn = [_each(x.delivered_each, n) for x in r]
        out = [_each(x.lost_each, n) for x in r]
        if any(a.size != n for a in inn + out):  # only the totals
            return (sum(x.delivered for x in r), sum(x.lost for x in r),
                    moved)
        return sum(inn, np.zeros(n)), sum(out, np.zeros(n)), moved

    def describe(self):
        for i, g in enumerate(self.cfg.channels):
            if has_events(g):
                continue
            share = format_g(g.flood_share) if 'flood_share' in g.given \
                else f'{rivers.FLOOD_SHARE:g} (median of measured rivers)'
            self.say(f'  river group {i + 1}: water times '
                     f'{format_g(g.factor)}, {_ncols(g.sources)} source(s), '
                     f'flood share {share}, mud with sand '
                     f'{format_g(g.mud_with_sand)}, change of course at '
                     f'{format_g(g.avulsion_depths)} depths, mouth bar at '
                     f'{format_g(g.mouth_bar_widths)} widths' +
                     (f', bends k = {format_g(g.bank_migration)} per year'
                      if g.bank_migration > 0 else '') +
                     (', slowed by high banks' if g.bank_migration > 0 and
                      g.bank_height else '') +
                     (', in mud at '
                      f'{format_g(g.mud_bank_speed)} of the speed'
                      if g.bank_migration > 0 and g.mud_bank_speed < 1
                      else '') +
                     (', loops cut off fill with mud' if g.mud_plugs
                      else '') +
                     (', bed over the width of the river' if g.full_width
                      else '') +
                     (', belt down to the depth of the river'
                      if g.belt_to_depth else '') +
                     (', change of course by the height above the plain'
                      if g.avulsion_above_plain else '') +
                     (', flood mud thinning over '
                      f'{format_g(g.flood_mud_length)} m to '
                      f'{format_g(g.flood_mud_far_share)} of the rise far '
                      'away' if g.flood_mud_length > 0 else ''))
            if 0 < g.flood_mud_length < self.settings.dx:
                self.say('  river group '
                         f'{i + 1}: flood_mud_length is less than a cell '
                         f'({self.settings.dx:g} m): the volume of the mud is '
                         'right, not its form')

    def sources(self, t):
        """The sources acting in the step, in the order of this step"""
        out = []
        mid = 0.5 * (float(t.begin) + float(t.end))
        st = self.settings
        for i, g in enumerate(self.cfg.channels):
            if has_events(g) or g.factor == 0:
                continue
            water = float(g.factor) * float(g.time_curve(mid, 1.0))
            tab = np.asarray(g.sources, np.float64)
            for j in range(_ncols(tab)):
                x, y, q = tab[0, j], tab[1, j], tab[2, j] * water
                if not q > 0:
                    continue
                ix = int(math.floor(x / st.dx + 0.5))
                iy = int(math.floor(y / st.dx + 0.5))
                ix = min(max(ix, 0), st.nx - 1)
                iy = min(max(iy, 0), st.ny - 1)
                out.append(((i, j), rivers.Source(
                    iy * st.nx + ix, q, tab[3:, j].copy(),
                    float(g.flood_share) if 'flood_share' in g.given
                    else -1.0, float(g.mud_with_sand),
                    float(g.avulsion_depths),
                    f'group {i + 1} source {j + 1}',
                    float(g.bank_migration), float(g.old_bank_speed),
                    float(g.mouth_bar_widths), bool(g.full_width),
                    bool(g.avulsion_above_plain), float(g.flood_mud_length),
                    float(g.flood_mud_far_share), bool(g.belt_to_depth),
                    bool(g.bank_height), float(g.mud_bank_speed),
                    bool(g.mud_plugs))))
        if len(out) > 1:  # the order changes from step to step
            k = t.step % len(out)
            out = out[k:] + out[:k]
        return out

    def run(self, t, s) -> bool:
        st = self.settings
        if self.work is None:
            self.work = rivers._Work(st.nx, st.ny, s.strata.nsed)
        sea = float(mean_sea_level(self.cfg.time.sealevel_curve, t.begin,
                                   t.end))
        h = np.ascontiguousarray(s.top.T, np.float64).ravel()
        seconds = float(t.end - t.begin) * rivers.SECONDS_PER_KA
        # rock of erodibility 0 (bedrock units) is not cut
        rock = s.rock_erodibility
        rock_cut = (rock.ravel(order='F') > 0) if rock.size else None
        now = self.sources(t)
        for key, src in now:
            sr = self.runs.setdefault(key, rivers.SourceRun())
            others = [x for k, s2 in now if k != key and k in self.runs
                      for x in rivers.courses(self.runs[k], s2, st)] \
                if src.plain_length > 0 else ()
            try:
                rivers.run_source(h, s.strata, src, sr, st, seconds, sea,
                                  self.work, self.say, rock_cut, others)
            except RuntimeError as e:
                self.say(f'\nERROR: in step {t.step + 1}: {e}')
                return False
        s.top[...] = h.reshape(st.ny, st.nx).T.astype(REAL)
        self.calls += 1
        bad = _first_nonfinite(s.top)
        if bad:
            return self.not_number(t, 'surface', *bad)
        return True

    def report_totals(self):
        for (i, j), sr in sorted(self.runs.items()):
            share = sr.flood_time / sr.time if sr.time > 0 else 0.0
            self.say(f'  river group {i + 1} source {j + 1}: supply '
                     f'{sr.delivered * 1e-9:.6g} km3, '
                     f'{sr.lost * 1e-9:.6g} km3 of it out over the grid '
                     'edges' + (f' ({sr.rock * 1e-9:.6g} km3 more taken from'
                                ' the basement where the river cut through '
                                'the layers)' if sr.rock > 0 else '') +
                     f'; flood share {share:.4g} (mean over the time)' +
                     (f', supply above the load of the river in {sr.over} '
                      'step(s)' if sr.over
                      else '') +
                     f'; {sr.parts} part(s) of steps, {sr.avulsions} '
                     'change(s) of course' +
                     (f', {sr.jumps} jump(s) of the course over more than '
                      f'{rivers.JUMP_WIDTHS:g} widths ({sr.jumps_change} '
                      f'after a change of course, {sr.jumps_bar} round a '
                      'mouth bar)' if sr.jumps else '') +
                     (f', {sr.cutoffs} neck cutoff(s)' if sr.cutoffs
                      else '') +
                     (f'; {sr.plugs} loop(s) cut off filled with '
                      f'{sr.plug_mud * 1e-9:.6g} km3 of mud, after '
                      f'{sr.plug_time / max(sr.plugs, 1) / 3.15576e7:.3g} '
                      'years on average, at most '
                      f'{sr.plug_longest / 3.15576e7:.3g}; '
                      f'{sr.plug_dug * 1e-9:.6g} km3 of belt dug out of them,'
                      f' {sr.plug_back * 1e-9:.6g} km3 taken again by the '
                      f'river before, {len(sr.loops)} loop(s) not full yet'
                      if sr.plugs or sr.loops else '') +
                     (f'; {sr.worked * 1e-9:.6g} km3 of ground worked over '
                      f'into belt with {sr.worked_sand * 1e-9:.6g} km3 of '
                      'sand and gravel from the load, down to the depth of '
                      f'the river {sr.full} of {sr.stays} times it came to a '
                      'cell' + (', after '
                                f'{sr.full_time / sr.full / 3.15576e7:.3g} '
                                'years on average' if sr.full else '')
                      if sr.worked > 0 else '') +
                     (f'; flood mud on the plain {sr.plain * 1e-9:.6g} km3'
                      if sr.plain > 0 else '') +
                     (f', short of mud in {sr.plain_short} part(s) (the '
                      f'plain would have taken {sr.plain_asked * 1e-9:.6g} '
                      'km3)' if sr.plain_short else ''))


# Waves

EDGE_NAMES = ('west', 'east', 'south', 'north')
EVENTS = 20  # Events of the solver written to the log in one step, at most


# Turbidity currents (stage 5b)

class TurbidityCurrents(_Counts, Process):
    name = 'turbidity'
    after = None  # the surface when this process last ran

    def __init__(self, cfg, state, log=sys.stderr):
        super().__init__(cfg, log)
        nx, ny = state.top.shape
        # one value per sediment of the run (with [provenance] per copy)
        pore = cfg.compaction.porosity
        self.settings = turbidity.Settings(nx, ny, float(state.cellside),
                                           state.diameters, pore)
        self.runs = {}  # (group, source) -> turbidity.SourceRun
        # ka since the first step (of the earlier run, when continued)
        self.elapsed = state.elapsed_before
        self.work = None
        self.nsed = state.strata.nsed

    def counts(self):
        r = [x for x in self.runs.values() if x.supplied is not None]
        n = self.nsed
        return (sum((x.supplied for x in r), np.zeros(n)),
                sum((x.lost for x in r), np.zeros(n)),
                sum(x.eroded + x.deposited for x in r))

    def describe(self):
        for i, g in enumerate(self.cfg.channels):
            if not has_events(g):
                continue
            self.say(f'  turbidity current group {i + 1}: discharge times '
                     f'{format_g(g.factor)}, {_ncols(g.sources)} source(s), '
                     f'every {format_g(g.event_period)} ka for '
                     f'{format_g(g.event_duration)} s, c_D* '
                     f'{format_g(g.drag)}, spreading '
                     f'{format_g(g.spreading_angle)} degrees, mud eroded '
                     f'above {format_g(g.mud_critical_stress)} Pa at '
                     f'{format_g(g.mud_erosion_rate)} kg/m2/s' +
                     ('' if not {'fresh_mud_stress', 'fresh_mud_rate'} &
                      set(g.given) else ', mud just laid taken up again '
                      f'above {format_g(g.fresh_mud_stress)} Pa at '
                      f'{format_g(g.fresh_mud_rate)} kg/N/s'))

    def run(self, t, s) -> bool:
        st = self.settings
        if self.work is None:
            self.work = turbidity.Work(st.nx, st.ny, s.strata.nsed)
        before = self.elapsed
        self.elapsed = before + float(t.duration)
        mid = 0.5 * (float(t.begin) + float(t.end))
        sea = float(mean_sea_level(self.cfg.time.sealevel_curve, t.begin,
                                   t.end))
        # a copy: s.top.T may be a view
        h = np.array(s.top.T, np.float64, order='C').ravel()
        first = h.copy()
        if self.after is not None and not np.array_equal(self.after, s.top):
            for sr in self.runs.values():  # other processes moved the bed:
                sr.path = []               # the paths are taken anew
        for i, g in enumerate(self.cfg.channels):
            if not has_events(g):
                continue
            period = float(g.event_period)
            # whole events (the slack is for the rounding of the times)
            events = int(self.elapsed / period + 1.0e-6) - \
                int(before / period + 1.0e-6)
            scale = float(g.factor) * float(g.time_curve(mid, 1.0))
            if events <= 0 or not scale > 0:
                continue
            tab = np.asarray(g.sources, np.float64)
            for j in range(_ncols(tab)):
                x, y = tab[0, j], tab[1, j]
                water = tab[2, j] * scale
                sediment = tab[3:, j] * scale
                if not (water > 0 and sediment.sum() > 0):
                    continue
                ix = min(max(int(math.floor(x / st.dx + 0.5)), 0), st.nx - 1)
                iy = min(max(int(math.floor(y / st.dx + 0.5)), 0), st.ny - 1)
                src = turbidity.Source(
                    iy * st.nx + ix, water, sediment,
                    float(g.event_duration), float(g.drag),
                    float(g.spreading_angle),
                    float(g.source_width) if g.source_width > 0 else st.dx,
                    float(g.source_thickness) if g.source_thickness > 0
                    else None, f'group {i + 1} source {j + 1}',
                    float(g.mud_critical_stress), float(g.mud_erosion_rate),
                    g.where, float(g.fresh_mud_stress),
                    float(g.fresh_mud_rate))
                sr = self.runs.setdefault((i, j), turbidity.SourceRun())
                try:
                    turbidity.run_source(h, s.strata, src, sr, st, events,
                                         sea, self.work, self.say)
                except InputError as e:
                    self.say(f'\nERROR: {e}')
                    return self.failed(t)
        if not np.isfinite(h).all():
            bad = int(np.argmin(np.isfinite(h)))
            return self.not_number(t, 'surface', bad % st.nx, bad // st.nx)
        change = (h - first).reshape(st.ny, st.nx).T
        s.top[...] += change.astype(REAL)
        self.after = s.top.copy()
        return True

    def report_totals(self):
        for (i, j), r in sorted(self.runs.items()):
            if r.supplied is None:
                continue
            self.say(f'  turbidity group {i + 1} source {j + 1}: '
                     f'{r.events:.6g} events, {r.paths} path(s) taken; '
                     f'supplied {r.supplied.sum() * 1e-9:.6g} km3 of '
                     f'deposit, eroded {r.eroded * 1e-9:.6g} km3, laid down '
                     f'{r.deposited * 1e-9:.6g} km3 (of it '
                     f'{r.basins * 1e-9:.6g} from the clouds in closed '
                     f'basins, {r.ends * 1e-9:.6g} around ends on open '
                     f'ground), lost over the edges '
                     f'{r.lost.sum() * 1e-9:.6g} km3')


class Waves(_Counts, Process):
    name = 'waves'
    bed_speed = False  # Not in checkpoints from before bed_speed_curve
    told_unused = False

    def __init__(self, cfg, log=sys.stderr):
        super().__init__(cfg, log)
        self.last_step = None  # ka, sub-step of the sediment movement
        self.outside = None  # Bed outside open edges (wave_strip.py)
        self.updates = 0  # computations of the waves
        self.short = 0  # times they were kept though the bed changed more
        self.drift_lost = 0.0
        self.edges = np.zeros(4)  # m3 out over the west, east, south, north
        self.events = {'again': 0, 'sweeps': 0}  # Of the solver, in all
        self.came = self.left = 0.0  # W, summed over the steps
        self.average = cfg.wave_fronts.transport == 'average'
        self.bed_speed = ipg.uses_bed_speed(cfg.growth)
        self.constants = None  # Settling speed and porosity of the sediments
        # For eq. 6 (model/loop.py): m3 of each sediment out over the grid
        # edges (negative: in), and m3 moved between cells
        self.out_each = None
        self.moved_volume = 0.0

    def counts(self):
        n = 0 if self.out_each is None else self.out_each.size
        return np.zeros(n), _each(self.out_each, n), self.moved_volume

    def describe(self):
        if self.average:
            for i, g in enumerate(self.cfg.waves):
                self.say(f'  wave group {i + 1}: {_ncols(g.sources)} '
                         f'source(s), height times {format_g(g.factor)}, '
                         f'sediment factor {format_g(g.sed_factor)}')
            self.say('  waves: transport "average": friction and breaking, '
                     'sediment carried down the slope (Bailard 1981)')
            return
        for i, g in enumerate(self.cfg.waves):
            self.say(f'  wave group {i + 1}: {_ncols(g.sources)} source(s), '
                     f'{format_g(100 * g.factor)} % of the time, sediment '
                     f'factor {format_g(g.sed_factor)}')
        wf = self.cfg.wave_fronts
        if wf.limit is None:
            breaking = 'breaking of irregular waves (Battjes and Janssen ' \
                '1978), breaker index ' + (
                    format_g(wf.breaker_index) if wf.breaker_index is not None
                    else 'of Battjes and Stive (1985)')
        else:
            breaking = f'sharp breaking limit {format_g(wf.limit)} (Miche ' \
                '1944)' if wf.limit > 0 else 'no breaking'
        self.say('  waves: ' +
                 (f'shortest paths over {wf.neighbours} neighbours'
                  if wf.neighbours else 'fast marching') +
                 f', {breaking}, friction ' +
                 (format_g(wf.friction) if wf.friction > 0
                  else 'of Swart (1974)'))
        self.say(f'  sediment moved by waves: efficiency '
                 f'{format_g(wf.transport_efficiency)}, waves computed again '
                 f'when the bed has changed by {format_g(wf.max_change)} m' +
                 (f', onshore drift with efficiency '
                  f'{format_g(wf.onshore_efficiency)}'
                  if wf.onshore_efficiency > 0 else ''))
        self.say('  grid edges for the sediment moved by waves: ' +
                 ', '.join(f'{n} {rule}' for n, rule in
                           zip(EDGE_NAMES, wf.edges)) + (
                     '; open: offshore, but side where the coast crosses '
                     'the edge' if 'open' in wf.edges else ''))

    def report_totals(self):
        self.say(f'  waves were computed {self.updates} times')
        if self.average:
            n = max(self.updates, 1)
            self.say(f'  wave power, mean of the steps: {self.came / n:.6g} W '
                     f'came in, {self.left / n:.6g} W left over the grid '
                     'edges, the rest was spent')
            return
        self.say(f'  sediment moved by waves: {self.events["again"]} step(s) '
                 'of the solver done again, the mass balances stopped '
                 f'unsettled at the sweep limit {self.events["sweeps"]} '
                 'time(s)')
        if any(x != 'closed' for x in self.cfg.wave_fronts.edges):
            self.say('  sediment moved by waves out over the open grid edges '
                     '(km3, negative: in): ' + ', '.join(
                         f'{n} {v * 1e-9:.6g}' for n, v, o in
                         zip(EDGE_NAMES, self.edges,
                             self.cfg.wave_fronts.edges) if o != 'closed') +
                     f'; in all {self.edges.sum() * 1e-9:.6g}')
        if self.short:
            self.say(f'WARNING: waves: {self.short} time(s) the bed changed '
                     'by more than '
                     f'{format_g(self.cfg.wave_fronts.max_change)} m before '
                     'the shortest time between two computations of the waves '
                     'had passed; [stability] cap_factor makes that time '
                     'shorter, [wave_fronts] max_change allows more')
        if self.cfg.wave_fronts.onshore_efficiency > 0:
            self.say(f'  onshore drift carried {self.drift_lost * 1e-9:g} '
                     'km3 out over the grid edges')

    def run(self, t, s) -> bool:
        out = s.writer
        shape = s.top.shape
        # The maps are made in the first step (and written with the initial
        # state, unless carried from the result continued from), then reset
        if not s.wave_energy.size:
            s.wave_energy = np.zeros(shape, REAL)
            if 'WAVE_ERG_MAP' not in s.carried:
                out.write(Record('WAVE_ERG_MAP', s.wave_energy))
        else:
            s.wave_energy.fill(0)
        if not s.wave_energy_x.size or not s.wave_energy_y.size:
            s.wave_energy_x = np.zeros(shape, REAL)
            s.wave_energy_y = np.zeros(shape, REAL)
            if 'WAVE_ERGVX_MAP' not in s.carried:
                out.write(Record('WAVE_ERGVX_MAP', s.wave_energy_x))
            if 'WAVE_ERGVY_MAP' not in s.carried:
                out.write(Record('WAVE_ERGVY_MAP', s.wave_energy_y))
        else:
            s.wave_energy_x.fill(0)
            s.wave_energy_y.fill(0)
        if not s.wave_height.size:
            s.wave_height = np.zeros(shape, REAL)
        if self.out_each is None:
            self.out_each = np.zeros(s.strata.nsed)
        cfg = self.cfg
        wf = cfg.wave_fronts
        if self.average:
            return self.spread(t, s)
        diameters = _class_diameters(s)
        if not self.told_unused:
            self.told_unused = True
            unused = [k for k, given in (
                ('rock_wear', cfg.rock_wear >= 0),
                ('roughness', cfg.roughness is not None)) if given]
            if unused:
                self.say('WARNING: [sediments] ' + ' and '.join(unused) +
                         ' act(s) on waves of transport = "average" only; '
                         'the shoreface waves do not use it')
        if wf.roughness < 0:
            wf.roughness = REAL(bed_roughness(diameters))
        sea = float(mean_sea_level(cfg.time.sealevel_curve, t.begin, t.end))
        begin, end = float(t.begin), float(t.end)

        def waves(surface):
            return wave_sources(surface, float(s.cellside), sea,
                                0.5 * (begin + end), cfg.waves, wf)

        try:
            check_time_share(cfg.waves, 0.5 * (begin + end))
        except ValueError as e:
            self.say(f'\nERROR: waves in step {t.step + 1}: {e}')
            return False

        drift = wf.onshore_efficiency > 0
        if any(g.factor > 0 and g.sed_factor > 0 for g in cfg.waves):
            # With the onshore drift, eq. 8 moves sediment down the slope only
            try:
                r = move_by_waves(
                    s.top, s.strata, s.cellside, end - begin, sea, waves,
                    diameters, cfg.mixing_depth,
                    float(wf.transport_efficiency), float(wf.max_change),
                    not drift, self.last_step,
                    MIN_STEP * CAP / s.stability.cap(CAP), edges=wf.edges,
                    outside=self.outside)
            except RuntimeError as e:
                self.say(f'\nERROR: waves in step {t.step + 1}, {begin:g} to '
                         f'{end:g} ka: {e}')
                return False
            self.last_step, self.outside = r['step'], r['outside']
            self.edges += r['edges'].sum(axis=1)
            self.out_each += r['edges'].sum(axis=0)
            self.moved_volume += float(r['moved']) * float(s.cellside) ** 2
            for n, (when, kind, text) in enumerate(r['events']):
                self.events[kind] += 1
                if n < EVENTS:
                    self.say(f'  waves, step {t.step + 1} at '
                             f'{begin + when:.6g} ka: {text}')
            if len(r['events']) > EVENTS:
                self.say(f'  waves, step {t.step + 1}: and '
                         f'{len(r["events"]) - EVENTS} more such events')
            if r['rules'] and any(x != 'closed' for x in r['rules']):
                wide = r['outside'].wide if r['outside'] else (0,) * 4
                names = [f'{x}, {w} cells' if w else x
                         for x, w in zip(r['rules'], wide)]
                self.say(f'  waves, step {t.step + 1}: out over the grid '
                         'edges (m3, negative: in): ' + ', '.join(
                             f'{n} ({x}) {v:.6g}' for n, x, v in zip(
                                 EDGE_NAMES, names,
                                 r['edges'].sum(axis=1)) if x != 'closed'))
                for e in r['cut']:
                    self.say(f'WARNING: waves, step {t.step + 1}: outside '
                             f'the {EDGE_NAMES[e]} edge the ' +
                             ('waves move the sea floor'
                              if r['outside'].slope[e] else
                              'changes of the bed go on') +
                             f' beyond the {wide[e]} cells that are '
                             'followed, the most that are; the bed is held '
                             'there')
            most = 100 * wave_shoreface.SHALLOW
            for e, share in sorted(r['shallow'].items()):
                self.say(f'WARNING: waves, step {t.step + 1}: the pinned '
                         f'{EDGE_NAMES[e]} edge is shallow: K there reaches '
                         f'{100 * share:.3g} % of the largest K of the map '
                         f'(more than {most:g} %), so sediment can cross it '
                         'without limit; '
                         f'{EDGE_NAMES[e]}_edge = "open" avoids it')
            self.updates += r['updates']
            self.short += r['short']
            s.stability.passes(WAVES, r['steps'], r['short'] > 0)
        # The maps are those of the waves over the bed as it is now
        e = wave_energy(waves(s.top), shape)
        self.updates += 1
        s.wave_energy += e['dissipation'].astype(REAL)
        s.wave_energy_x += e['ex'].astype(REAL)
        s.wave_energy_y += e['ey'].astype(REAL)
        s.wave_height[...] = e['height']
        if self.bed_speed:  # Of the significant height: sqrt(2) Hrms
            s.wave_bed_speed = (math.sqrt(2.0) * e['ubot']).astype(REAL)
        bad = _first_nonfinite(s.wave_energy)
        if bad:
            return self.not_number(t, 'wave energy', *bad)
        if drift:
            self.drift_lost += drift_sediment(
                s.top, s.strata, s.cellside, t.begin, t.end, sea, e,
                wf.onshore_efficiency, e['period'], diameters, s.mobility,
                cfg.mixing_depth, lost_each=self.out_each, edges=wf.edges)
        return True

    def spread(self, t, s) -> bool:
        """A step with transport = "average" (processes/wave_power.py)"""
        cfg = self.cfg
        begin, end = float(t.begin), float(t.end)
        sea = float(mean_sea_level(cfg.time.sealevel_curve, t.begin, t.end))
        n = s.strata.ncopy
        rough = None if cfg.roughness is None else \
            np.repeat(np.asarray(cfg.roughness, np.float64), n)
        ks = median_roughness(s.strata, s.diameters, cfg.mixing_depth, rough)
        p = wave_power(s.top, float(s.cellside), sea, 0.5 * (begin + end),
                       cfg.waves, ks)
        self.updates += 1
        self.came += p['came']
        self.left += p['left']
        s.wave_energy[...] = p['energy']
        s.wave_energy_x[...] = p['ex']
        s.wave_energy_y[...] = p['ey']
        s.wave_height[...] = p['height']
        if self.bed_speed:  # Of the significant height: sqrt(2) Hrms
            s.wave_bed_speed = (math.sqrt(2.0) * p['ub']).astype(REAL)
        bad = _first_nonfinite(s.wave_energy)
        if bad:
            return self.not_number(t, 'wave energy', *bad)
        if self.constants is None:
            pore = cfg.compaction.porosity
            pore = pore if len(pore) else None
            self.constants = sediment_constants(s.diameters, pore)
        rates = transport_rates(p['u3'], p['u5'], *self.constants)
        # Eq. 7 has no flux over the grid edges (processes/wave_power.py)
        wear = None if cfg.loose_basement else \
            rock_wear(p['v2'], float(cfg.rock_wear))
        try:
            moved, _ = carry_by_waves(s.top, s.strata, s.cellside, begin, end,
                                      rates, bed_in_motion(p['surf'],
                                                           cfg.mixing_depth),
                                      wear=wear)
        except ArithmeticError as e:
            self.say(f'\nERROR: {e} (step {t.step + 1})')
            return False
        self.moved_volume += float(moved) * float(s.cellside) ** 2
        bad = _first_nonfinite(s.top)
        if bad:
            return self.not_number(t, 'surface', *bad)
        return True


class WaveCurrents(_Counts, Process):
    """The longshore current and drift (processes/wave_currents.py). Its
    volumes are those of each sediment over the grid edges and between the
    cells"""
    name = 'wave currents'

    def __init__(self, cfg, log=sys.stderr):
        super().__init__(cfg, log)
        self.lost_each = self.gained_each = None
        self.moved_volume = 0.0
        self.steps = self.updates = 0
        self.edge = {k: np.zeros(4) for k in ('supplied', 'came', 'kept')}

    def describe(self):
        c = self.cfg.wave_currents
        self.say(f'  wave currents: longshore current of Longuet-Higgins '
                 f'(1970), drag {format_g(c.drag)}, mixing '
                 f'{format_g(c.mixing)}; CERC drift, coefficient '
                 f'{format_g(c.transport_coefficient)}, breaker index '
                 f'{format_g(c.breaker_index)}; sand only')
        words = []
        for name, x, rule in zip(EDGE_NAMES, c.inflow,
                                 self.cfg.wave_fronts.edges):
            words.append(f'{name} ' + (
                'closed' if rule == 'closed' else
                'none' if isinstance(x, str) and x == 'none' else
                'as from a shore that continues' if isinstance(x, str) else
                f'{x.sum():.6g} m3/s'))
        self.say('  wave currents: sand that comes in over the edges: ' +
                 ', '.join(words))

    def run(self, t, s) -> bool:
        cfg = self.cfg
        sea = float(mean_sea_level(cfg.time.sealevel_curve, t.begin, t.end))
        mid = 0.5 * (float(t.begin) + float(t.end))
        if not s.current_x.size:  # first step: written like the wave maps
            s.current_x = np.zeros(s.top.shape, REAL)
            s.current_y = np.zeros(s.top.shape, REAL)
            if 'WAVE_CUR_VX_MAP' not in s.carried:
                s.writer.write(Record('WAVE_CUR_VX_MAP', s.current_x))
            if 'WAVE_CUR_VY_MAP' not in s.carried:
                s.writer.write(Record('WAVE_CUR_VY_MAP', s.current_y))
        diameters = _class_diameters(s)
        if self.gained_each is None:
            self.lost_each = np.zeros(s.strata.nsed)
            self.gained_each = np.zeros(s.strata.nsed)
        wf = cfg.wave_fronts
        if wf.transport != 'average' and wf.roughness < 0:
            wf.roughness = REAL(bed_roughness(diameters))
        # one value per sediment of the run (with [provenance] per copy)
        pore = cfg.compaction.porosity
        # The waves of transport = "average" never cross the edges; the
        # drift does, unless an edge is closed
        closed = [x == 'closed' for x in wf.edges]

        def waves(surface):
            return run_waves(surface, s.strata, float(s.cellside), sea, mid,
                             cfg, s.diameters)

        try:
            check_inflow(cfg.wave_currents, s.diameters, closed)
            if wf.transport != 'average':
                check_time_share(cfg.waves, mid)
            r = move_by_longshore(s.top, s.strata, s.cellside, t.begin,
                                  t.end, sea, waves, cfg, s.diameters,
                                  pore, closed)
        except (ValueError, ArithmeticError) as e:
            self.say(f'\nERROR: wave currents in step {t.step + 1}: {e}')
            return False
        s.current_x[...] = r['vx']
        s.current_y[...] = r['vy']
        bad = _first_nonfinite(s.current_x) or \
            _first_nonfinite(s.current_y)
        if bad:
            return self.not_number(t, 'current', *bad)
        bad = _first_nonfinite(s.top)
        if bad:
            return self.not_number(t, 'surface', *bad)
        self.lost_each += r['lost']
        self.gained_each += r['got']
        for k, x in self.edge.items():
            x += r[k]
        self.moved_volume += r['moved']
        self.steps += r['steps']
        self.updates += r['updates']
        return True

    def counts(self):
        n = 0 if self.gained_each is None else self.gained_each.size
        return (_each(self.gained_each, n), _each(self.lost_each, n),
                self.moved_volume)

    def report_totals(self):
        lost = 0.0 if self.lost_each is None else self.lost_each.sum()
        got = 0.0 if self.gained_each is None else self.gained_each.sum()
        self.say(f'  wave currents carried {lost * 1e-9:g} km3 out over '
                 f'the grid edges and brought {got * 1e-9:g} km3 in, moving '
                 f'{self.moved_volume * 1e-9:g} km3 between cells in '
                 f'{self.steps} sub-steps; their waves were computed '
                 f'{self.updates} times')
        for key, text in (
                ('supplied', 'given supply that came in'),
                ('came', 'sand from a shore that continues, which no source '
                 'of the run gave'),
                ('kept', 'WARNING: given supply that did not come in, as the '
                 'drift moved nothing at the edge')):
            if self.edge[key].any():
                self.say(f'  wave currents, {text} (km3): ' + ', '.join(
                    f'{n} {x * 1e-9:.6g}' for n, x in
                    zip(EDGE_NAMES, self.edge[key]) if x > 0))


# Dispersion

class Dispersion(_Counts, Process):
    name = 'dispersion'

    def __init__(self, cfg, state, log=sys.stderr):
        super().__init__(cfg, log)
        ncopy = state.strata.ncopy
        nclass = state.strata.nsed // ncopy

        def mobility(given, where):
            if given is not None and len(given) < nclass:
                raise InputError(f'{where}: mobility has {len(given)} '
                                 'value(s); it needs one for each of the '
                                 f'{nclass} sediments')
            return mobility_of_sizes(state.diameters, cfg.mobility_exponent,
                                     given, ncopy)

        # One row per group, one value per sediment
        self.general = mobility(cfg.mobility, cfg.mobility_where)
        self.mobility = [self.general if g.mobility is None else
                         mobility(g.mobility, g.mobility_where)
                         for g in cfg.dispersion]
        self.ncopy = ncopy
        self.nsed = state.strata.nsed
        self.moved_volume = 0.0  # m3 moved between cells, for eq. 6

    def counts(self):
        # the dispersion and the wave base keep the sediment in the grid
        # (no flux over the edges): each sediment is kept
        return np.zeros(self.nsed), np.zeros(self.nsed), self.moved_volume

    def describe(self):
        def listed(m):
            return ' '.join(f'{x:.4g}' for x in m[::self.ncopy])

        self.say(f'  mobility of the sediments: {listed(self.general)}')
        for i, g in enumerate(self.cfg.dispersion):
            self.say(f'  dispersion group {i + 1}: diffusivity '
                     f'{format_g(g.diffusivity)} m2/ka, '
                     f'{len(g.level_curve)} level curve point(s)' +
                     ('' if g.mobility is None else
                      f', mobility {listed(self.mobility[i])}'))
            if g.factor is not None:
                self.say(f'    (from factor = {format_g(g.factor)}, the old '
                         f'key: diffusivity = {OLD_DISPERSION_FACTOR} x '
                         'factor)')

    def run(self, t, s) -> bool:
        cfg = self.cfg
        bad = _first_nonfinite(s.top)
        if bad:
            self.say('\nERROR: the surface is NaN or infinite before the '
                     f'dispersion of step {t.step + 1} at node (ix, iy) = '
                     f'({bad[0]}, {bad[1]})')
            return False
        moved, _ = diffuse_slopes(s.top, s.strata, s.cellside, t.begin,
                                  t.end, cfg.time.sealevel_curve,
                                  cfg.dispersion, self.mobility,
                                  cfg.mixing_depth,
                                  s.stability.dispersion_number(),
                                  s.stability,
                                  loose_basement=bool(cfg.loose_basement))
        self.moved_volume += float(moved) * float(s.cellside) ** 2
        apply_wave_base(s.top, s.strata, s.cellside,
                        mean_sea_level(cfg.time.sealevel_curve, t.begin,
                                       t.end), t.end - t.begin,
                        cfg.dispersion)
        bad = _first_nonfinite(s.top)
        if bad:
            return self.not_number(t, 'surface', *bad)
        return True


# Sheet flow and stream power

class SheetFlow(_Counts, Process):
    name = 'sheet flow'

    def __init__(self, cfg, log=sys.stderr):
        super().__init__(cfg, log)
        self.lost = 0.0
        self.no_room = None  # m3 that found no room under the sea
        self.to_sea = 0.0
        self.lost_each = None  # m3 out over the grid edges, each sediment

    def counts(self):
        n = 0 if self.lost_each is None else self.lost_each.size
        return np.zeros(n), _each(self.lost_each, n), self.to_sea + self.lost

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
                s.writer.write(Record('SFLOW_DISCHARGE_MAP',
                                      s.sheet_discharge))
            if 'SFLOW_DEPTH_MAP' not in s.carried:
                s.writer.write(Record('SFLOW_DEPTH_MAP', s.sheet_depth))
        if self.lost_each is None:
            self.lost_each = np.zeros(s.strata.nsed)
            self.no_room = np.zeros(s.strata.nsed)
        q, d, lost, to_sea = move_by_sheet_flow(
            s.top, s.strata, s.cellside, t.begin, t.end, sea, s.diameters,
            cfg.sheet_flow, cfg.sheet_flow_sed_factor,
            cfg.sheet_flow_plume_length, s.mobility, cfg.mixing_depth,
            s.stability, lost_each=self.lost_each, no_room=self.no_room,
            manning=cfg.sheet_flow_manning)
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
        full = 0.0 if self.no_room is None else float(self.no_room.sum())
        if full > 0:
            self.say(f'  sheet flow: {full * 1e-9:g} km3 found no room '
                     'under the sea near where it came in and left the '
                     'model')
        self.say(f'  sheet flow brought {self.to_sea * 1e-9:g} km3 to the sea '
                 f'and carried {(self.lost - full) * 1e-9:g} km3 out over '
                 'the grid edges')


class StreamPower(_Counts, Process):
    name = 'stream power'

    def __init__(self, cfg, log=sys.stderr):
        super().__init__(cfg, log)
        self.lost = 0.0
        self.no_room = None  # m3 that found no room under the sea
        self.to_sea = 0.0
        self.discharge = None
        self.lost_each = None  # m3 out over the grid edges, each sediment

    def counts(self):
        n = 0 if self.lost_each is None else self.lost_each.size
        return np.zeros(n), _each(self.lost_each, n), self.to_sea + self.lost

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
        if self.lost_each is None:
            self.lost_each = np.zeros(s.strata.nsed)
            self.no_room = np.zeros(s.strata.nsed)
        self.discharge, lost, to_sea = erode_by_stream_power(
            s.top, s.strata, s.cellside, t.begin, t.end, sea, s.diameters,
            self.cfg.stream_power, s.mobility,
            s.rock_erodibility if s.rock_erodibility.size else None,
            s.stability, lost_each=self.lost_each, no_room=self.no_room)
        self.lost += lost
        self.to_sea += to_sea
        bad = _first_nonfinite(self.discharge)
        if bad:
            return self.not_number(t, 'discharge', *bad)
        return True

    def report_totals(self):
        full = 0.0 if self.no_room is None else float(self.no_room.sum())
        if full > 0:
            self.say(f'  stream power: {full * 1e-9:g} km3 found no room '
                     'under the sea near where it came in and left the '
                     'model')
        self.say(f'  stream power brought {self.to_sea * 1e-9:g} km3 to the '
                 f'sea and carried {(self.lost - full) * 1e-9:g} km3 out '
                 'over the grid edges')


# Hillslope diffusion

class Hillslope(_Counts, Process):
    name = 'hillslope'

    def __init__(self, cfg, log=sys.stderr):
        super().__init__(cfg, log)
        self.moved = 0.0
        self.to_sea = 0.0
        self.nsed = 0

    def counts(self):
        # nothing leaves the grid or comes in: each sediment is kept
        return np.zeros(self.nsed), np.zeros(self.nsed), self.moved

    def describe(self):
        h = self.cfg.hillslope
        text = f'  hillslope: diffusivity {format_g(h.diffusivity)} m2/ka'
        if h.critical_slope > 0:
            text += f', critical slope {format_g(h.critical_slope)}'
        self.say(text)

    def run(self, t, s) -> bool:
        sea = mean_sea_level(self.cfg.time.sealevel_curve, t.begin, t.end)
        self.nsed = s.strata.nsed
        moved, to_sea = diffuse_hillslopes(s.top, s.strata, s.cellside,
                                           t.duration, sea,
                                           self.cfg.hillslope, s.stability)
        self.moved += moved
        self.to_sea += to_sea
        return True

    def report_totals(self):
        self.say(f'  hillslope moved {self.moved * 1e-9:g} km3, '
                 f'{self.to_sea * 1e-9:g} km3 of it into the sea')


# Tides

class Tides(_Counts, Process):
    name = 'tides'

    def __init__(self, cfg, log=sys.stderr):
        super().__init__(cfg, log)
        self.totals = TideTotals()

    def counts(self):
        lost = self.totals.lost_each
        n = 0 if lost is None else lost.size
        return np.zeros(n), _each(lost, n), self.totals.eroded

    def describe(self):
        d = self.cfg.tide
        g = format_g
        text = (f'  tides: range {g(d.range)} m, period {g(d.period)} h, '
                f'erosion factor {g(d.factor)} m/ka, critical velocity ' +
                ' '.join(g(u) for u in d.critical_velocity) +
                f' m/s, sea at the grid edges below '
                f'{g(d.open_depth)} m, excursion ' +
                (f'at most {g(d.excursion)} m' if d.excursion > 0 else
                 'from the current'))
        if len(d.time_curve):
            text += ', range times the time curve'
        self.say(text)

    def run(self, t, s) -> bool:
        sea = mean_sea_level(self.cfg.time.sealevel_curve, t.begin, t.end)
        first = not s.tide_velocity.size
        bed = np.array(s.top, np.float64) if first else None
        s.tide_velocity = move_by_tides(s.top, s.strata, s.cellside,
                                        t.begin, t.end, sea, s.diameters,
                                        self.cfg.tide, self.totals,
                                        self.cfg.mixing_depth)
        if first and self.cfg.tide.range > 0:
            deep = float(self.cfg.tide.open_depth)
            water = float(sea) - bed
            wet = water > 0
            if np.count_nonzero(water[wet] < deep) * 2 > wet.sum():
                self.say(f'  tides: more than half of the water is shallower '
                         f'than open_depth ({format_g(deep)} m): the tide '
                         'comes in only at the grid edges deeper than that, '
                         'if there are any; set open_depth for a shallow bay')
        if first:  # first step: written as initial state too
            s.writer.write(Record('TIDE_VELOCITY_MAP', s.tide_velocity))
        bad = _first_nonfinite(s.top)
        if bad:
            return self.not_number(t, 'surface', *bad)
        return True

    def report_totals(self):
        lost = _each(self.totals.lost_each, 0)
        text = (f'  tides took up {self.totals.eroded * 1e-9:g} km3, laid '
                f'down {(self.totals.eroded - lost.sum()) * 1e-9:g} km3 '
                f'where the water is quiet and carried {lost.sum() * 1e-9:g} '
                'km3 out to the sea over the grid edges')
        if lost.sum() > 0:
            text += (' (each sediment: ' +
                     ' '.join(format_g(x * 1e-9) for x in lost) + ')')
        self.say(text)


def _check_tides(d, nsed):
    ok = d.critical_velocity.size == nsed and d.factor >= 0 and \
        d.period > 0 and d.open_depth >= 0 and d.excursion >= 0 and \
        all(u > 0 for u in d.critical_velocity)
    if not ok:
        raise InputError(f'[tide]: critical_velocity needs one value above 0 '
                         f'per sediment ({nsed}); factor, open_depth and '
                         'excursion must be 0 or more, period above 0')


# Pelagic rain

class Pelagic(_Counts, Process):
    name = 'pelagic'

    def __init__(self, cfg, log=sys.stderr):
        super().__init__(cfg, log)
        self.step = -1
        self.rained = 0.0

    def counts(self):
        return self.rained, 0.0, 0.0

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
            s.writer.write(Record('PELAGIC_MAP', s.pelagic))
        if t.step != self.step:  # the map holds the whole step
            s.pelagic = np.zeros(s.top.shape, REAL)
            self.step = t.step
        sea = mean_sea_level(self.cfg.time.sealevel_curve, t.begin, t.end)
        self.rained += rain_pelagic(
            s.top, s.strata, s.cellside, REAL(REAL(0.5) * (t.begin + t.end)),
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

class Organic(_Counts, Process):
    name = 'organic'

    def __init__(self, cfg, log=sys.stderr):
        super().__init__(cfg, log)
        self.step = -1
        self.before = None  # surface at the start of the (sub-)step
        self.carbon = None  # carbon buried in the step (g/m2)
        self.deposit = None  # deposit of the step (m)
        self.buried = 0.0  # organic carbon buried (g)

    def counts(self):
        return 0.0, 0.0, 0.0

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

    def move_columns(self, src, state):
        super().move_columns(src, state)
        for name in ('carbon', 'deposit'):
            g = getattr(self, name, None)
            if g is not None and g.shape == state.top.shape:
                move_grid(g, src)

    def run(self, t, s) -> bool:
        o = self.cfg.organic
        if not s.toc.size:  # first step: initial state
            s.toc = np.zeros(s.top.shape, REAL)
            s.oxygen = np.ones(s.top.shape, REAL)
            s.writer.write(Record('TOC_MAP', s.toc))
            s.writer.write(Record('OXYGEN_MAP', s.oxygen))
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
        and o.burial_rate > 0 and 0 < o.anoxic_rate < math.inf and \
        0 <= o.hardground_rate < math.inf and o.anoxic_efficiency >= 0 and \
        o.anoxic_efficiency <= 1 and o.omz_top >= 0 and o.omz_bottom >= 0 \
        and o.stagnant_depth >= 0 and o.dry_density > 0
    if not ok:
        raise InputError('[organic]: productivity, omz_top, omz_bottom and '
                         'stagnant_depth must be 0 or more, burial_max and '
                         'anoxic_efficiency 0 to 1, burial_rate and '
                         'dry_density above 0, anoxic_rate above 0 and '
                         'hardground_rate 0 or more (finite)')


# Karst

class Karst(_Counts, Process):
    name = 'karst'

    def __init__(self, cfg, log=sys.stderr):
        super().__init__(cfg, log)
        self.step = -1
        self.dissolved = 0.0

    def counts(self):
        return 0.0, self.dissolved, 0.0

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
            s.writer.write(Record('EXPOSURE_MAP', s.exposure))
            s.writer.write(Record('KARST_MAP', s.karst))
        if t.step != self.step:  # the maps hold the whole step
            s.exposure = np.zeros(s.top.shape, REAL)
            s.karst = np.zeros(s.top.shape, REAL)
            self.step = t.step
        self.dissolved += dissolve_exposed(
            s.top, s.strata, s.cellside, t.begin, t.end,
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

class Cementation(_Counts, Process):
    name = 'cementation'

    def __init__(self, cfg, log=sys.stderr):
        super().__init__(cfg, log)
        self.step = -1
        self.cemented = 0.0

    def counts(self):
        return 0.0, 0.0, self.cemented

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
            s.writer.write(Record('CEMENT_MAP', s.cement))
        if t.step != self.step:  # the map holds the whole step
            s.cement = np.zeros(s.top.shape, REAL)
            self.step = t.step
        self.cemented += cement_columns(
            s.top, s.strata, s.cellside, t.begin, t.end,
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

class SlopeFailure(_Counts, Process):
    name = 'slope failure'

    def __init__(self, cfg, log=sys.stderr):
        super().__init__(cfg, log)
        self.step = -1
        self.totals = SlopeFailureTotals()

    def counts(self):
        return 0.0, 0.0, self.totals.failed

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
            s.writer.write(Record('SLOPE_FAILURE_MAP', s.slope_failure))
        if t.step != self.step:  # the map holds the whole step
            s.slope_failure = np.zeros(s.top.shape, REAL)
            self.step = t.step
        sea = mean_sea_level(self.cfg.time.sealevel_curve, t.begin, t.end)
        fail_slopes(s.top, s.strata, s.cellside, sea, s.diameters,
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

class Growth(_Counts, Process):
    """Growth in place (processes/in_place_growth.py, stage 6): the exact
    piecewise solution; the layers go into the Strata"""
    name = 'growth'

    def __init__(self, cfg, state, log=sys.stderr):
        super().__init__(cfg, log)
        ruled = {g for g, _, _ in cfg.fuzzy_rules}
        self.laws = [ipg.group_law(g, i in ruled)
                     for i, g in enumerate(cfg.growth)]
        self.clarity = ipg.uses_turbidity(cfg.growth, cfg.fuzzy_sets,
                                          cfg.fuzzy_rules)
        self.grown_ids = ipg.grown_sediments(cfg.growth)
        self.settling = ipg.finest_settling(_class_diameters(state))
        self.length = cfg.growth_clarity_distance
        self.mixing = ipg.MUD_MIXING if cfg.growth_mud_mixing is None \
            else float(cfg.growth_mud_mixing)
        self.clastic_before = None
        self.total = 0.0
        self.total_each = None  # m3 grown, each sediment
        self.pieces = 0

    def counts(self):
        n = 0 if self.total_each is None else self.total_each.size
        return _each(self.total_each, n), np.zeros(n), 0.0

    def describe(self):
        ruled = {g for g, _, _ in self.cfg.fuzzy_rules}
        for i, g in enumerate(self.cfg.growth):
            if i in ruled:
                law = 'fuzzy rules, none above sea level'
            elif ipg.light_keys(g):
                law = (f'eq. 1, I0/Ik {format_g(g.surface_light)}/'
                       f'{format_g(g.saturating_light)}, k '
                       f'{format_g(g.light_extinction)} 1/m')
            elif g.factory == 'tropical' and (g.level_from_factory or
                                              not len(g.level_curve)):
                law = (f'eq. 1, I0/Ik {format_g(ipg.TROPICAL_LIGHT_RATIO)}, '
                       f'k {format_g(ipg.TROPICAL_EXTINCTION)} 1/m (inside '
                       'the published ranges 4.4-45 and 0.04-0.16 1/m)')
            elif len(g.level_curve):
                law = f'level curve of {len(g.level_curve)} points'
            else:
                law = 'the same rate at any depth'
            self.say(f'  growth group {i + 1}: factor {format_g(g.factor)} '
                     f'm/ka, sediment {format_g(g.sed_id)}' +
                     (f', factory {g.factory}' if g.factory else '') +
                     f'; law of depth: {law}; curve points: time '
                     f'{len(g.time_curve)}, energy {len(g.energy_curve)}, '
                     f'clarity {len(g.clarity_curve)}' +
                     (f', speed at the bed {len(g.bed_speed_curve)}'
                      if len(g.bed_speed_curve) else '') +
                     ('' if g.bed_speed_slope is None else
                      f' (not where steeper than '
                      f'{format_g(g.bed_speed_slope)} degrees)'))
        for i in sorted(ruled):
            n = sum(1 for g, _, _ in self.cfg.fuzzy_rules if g == i)
            self.say(f'  growth group {i + 1}: rate from {n} fuzzy rule(s)')
        if self.clarity:
            if self.length is not None:
                self.say(f'  muddy water: L = {format_g(self.length)} m '
                         '(clarity_distance)')
            else:
                self.say(f'  muddy water: L = sqrt(D h / w_s), D '
                         f'{format_g(self.mixing)} m2/s' +
                         (' (ASSUMED)' if self.cfg.growth_mud_mixing is None
                          else '') +
                         f', w_s {format_g(self.settling)} m/s (finest '
                         'sediment, Soulsby 1997)')
        self.say('  growth is solved exactly: no sub-steps')

    def prepare(self, t, s):
        if self.clarity:  # sediment not grown at the start of the step
            self.clastic_before = ipg.not_grown(s.strata, self.grown_ids)

    def run(self, t, s) -> bool:
        cfg = self.cfg
        sea = mean_sea_level(cfg.time.sealevel_curve, t.begin, t.end)
        if self.clarity:
            if not s.turbidity.size and 'TURBIDITY_MAP' not in s.carried:
                s.writer.write(Record('TURBIDITY_MAP',
                                      np.zeros(s.top.shape, REAL)))
            now = ipg.not_grown(s.strata, self.grown_ids)
            dur = float(t.duration)
            rate = np.maximum(now - self.clastic_before, 0.0) / dur \
                if dur > 0 else np.zeros(s.top.shape)
            depth = float(sea) - np.asarray(s.top, np.float64)
            tb, _ = ipg.spread_mud(rate, depth, float(s.cellside),
                                   self.length, self.mixing, self.settling)
            s.turbidity = tb.astype(REAL)
        sea0 = cfg.time.sealevel_curve(t.begin) \
            if len(cfg.time.sealevel_curve) else 0.0
        rates = ipg.fuzzy_rates(cfg.growth, cfg.fuzzy_sets, cfg.fuzzy_rules,
                                s.top, sea0, s.wave_energy, s.turbidity,
                                s.cellside)
        slope = np.degrees(np.arctan(bed_slope(s.top, s.cellside))) \
            if ipg.uses_bed_speed(cfg.growth) else ()
        coeff = ipg.coefficients(cfg.growth, s.top.shape, s.wave_energy,
                                 s.turbidity, rates, s.wave_bed_speed, slope)
        grown, npieces, _ = ipg.grow(s.top, t.begin, t.end,
                                     cfg.time.sealevel_curve, cfg.growth,
                                     coeff, self.laws)
        if not np.isfinite(grown).all():
            ix, iy = np.argwhere(~np.isfinite(grown.sum(axis=0)))[0]
            return self.not_number(t, 'growth', ix, iy)
        total = ipg.lay_growth(s.strata, s.top, cfg.growth, grown)
        area = float(s.cellside) ** 2
        self.total += float(total.sum()) * area
        if self.total_each is None:
            self.total_each = np.zeros(s.strata.nsed)
        for j, g in enumerate(cfg.growth):  # as lay_growth lays them
            i = int(REAL(g.sed_id) + REAL(0.5)) - 1
            self.total_each[i] += float(
                grown[j].astype(REAL).sum(dtype=np.float64)) * area
        self.pieces = max(self.pieces, npieces)
        if s.stability is not None:
            s.stability.record(GROWTH, npieces, 0, 0, 0)
        return True

    def report_totals(self):
        self.say(f'  growth laid down {self.total * 1e-9:g} km3')


def _check_growth(cfg, ndiam, shape):
    for i, g in enumerate(cfg.growth):
        sid = REAL(g.sed_id)
        if int(sid + REAL(0.5)) < 1 or sid > ndiam:
            raise InputError(f'[[growth]] {i + 1}: sed_id ({format_g(sid)}) '
                             f'must be a sediment, 1 to {ndiam}')
    ipg.check_groups(cfg.growth, shape)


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


def _count_active(groups, key='factor'):
    return sum(1 for g in groups if getattr(g, key) != 0)


def _needs_mobility(p):
    """Does the process p exchange sediment with a flow (core/exchange.py)?"""
    if isinstance(p, Waves):
        return p.cfg.wave_fronts.onshore_efficiency > 0
    if isinstance(p, CoastalEvents):
        return len(p.cfg.events.floods) > 0
    return isinstance(p, (SheetFlow, StreamPower))


def make_transport(cfg, state, log=sys.stderr) -> list[Process]:
    """The transport processes of a run, in the order they run. Raises
    InputError."""
    nx, ny = state.top.shape
    ndiam = len(state.diameters)
    _check_growth(cfg, ndiam, (nx, ny))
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
    if events_on(cfg.events):
        out.append(CoastalEvents(cfg, log))
    if waves:
        out.append(Waves(cfg, log))
    if cfg.wave_currents.on:
        if waves:
            out.append(WaveCurrents(cfg, log))
        else:
            print('WARNING: [wave_currents] needs [[wave]] groups: ignored',
                  file=log)
    if _count_active(cfg.dispersion, 'diffusivity') > 0 or \
            has_wave_base(cfg.dispersion):
        out.append(Dispersion(cfg, state, log))
    if channels:
        if any(not has_events(g) and g.factor != 0 for g in cfg.channels):
            out.append(Rivers(cfg, state, log))
        if any(has_events(g) for g in cfg.channels):
            out.append(TurbidityCurrents(cfg, state, log))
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
        out.append(Growth(cfg, state, log))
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
    users = []
    for p in out:
        if _needs_mobility(p):
            users.append(p.name)
            state.mobility = _mobility(cfg, state)
    if users:
        rule = ('the given [sediments] mobility' if cfg.mobility is not None
                else f'(1 mm / D)^{format_g(cfg.mobility_exponent)} '
                '(ASSUMED, stage 3)')
        print(f'Mobility of the sizes: {rule}, used by ' + ', '.join(users),
              file=log)
    return out


def _mobility(cfg, state):
    """Mobility of each sediment for the processes that exchange sediment
    with a flow and have no grain-size physics of their own (stage 7,
    section 2.6): the law of slope dispersion, M = (1 mm / D)^exponent
    (exponent ASSUMED, default 0.3) or the [sediments] mobility given"""
    return mobility_of_sizes(state.diameters, cfg.mobility_exponent,
                             cfg.mobility, state.strata.ncopy)


__all__ = ['StepTime', 'make_transport', 'mean_sea_level']
