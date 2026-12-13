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

Seismic after Li and AlKawai (2026), off by default
([carbonatePlatform.seismic]): one row is recorded through the run and,
at the end, taken through textures, compaction, diagenesis and rock
physics to synthetic sections (seismic.py), written as SEG-Y beside the
result with a table of measures by zone.
"""

from __future__ import annotations

import math
import os
import sys

import numpy as np

from ..core.grid_ops import interpolate_value
from ..core.packed import Packed
from ..io import grid_writer as gw
from ..io.seismic_files import SeismicFileError, SegyTrace, write_segy
from ..io.numbers import format_g
from ..numerics import REAL
from ..paleoEnvironment.process import _lay, _slope
from ..processes.base import Process
from . import automaton as ca
from . import production as pp
from . import seismic as sm
from . import statistics as st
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
        self.settled = np.zeros(len(F))   # m3 per factory over the run
        self.broken = 0.0                 # m3 taken back over the run
        self.carried = np.zeros(len(F))   # m3 carried onshore or
        #                                   downslope per factory
        # factories whose carried sediment the statistics keep apart
        self.moving = ([i for i, f in enumerate(F)
                        if f.cellular and f.transport_fraction > 0]
                       if s.downslope_transport else [])
        self.carry_moves = 0
        self.moves = 0                    # most transport sub-steps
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

    @staticmethod
    def _max_depth(f, s):
        """Depth (m) below which f can neither hold nor take a node"""
        if f.max_depth is None:
            return np.inf
        if f.max_depth != 'light':
            return float(f.max_depth)
        if f.profile == 'bell':  # factor 1e-6 of max_rate
            return f.peak_depth + f.width * 1e6 ** (0.5 / f.sharpness)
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
            if s.neighbour_depth_limit > 0:
                self.say(f'    neighbours weighed by depth difference, '
                         f'limit {g(s.neighbour_depth_limit)} m')
        if s.production_curve is not None:
            self.say('    production curve in time')
        if s.settling_half_life > 0:
            self.say(f'    active layer: settling half-life '
                     f'{g(s.settling_half_life)} ka, breakdown '
                     f'{g(s.breakdown_rate)} m/ka')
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
            if s.settling_half_life > 0:
                extra.append(f'settles as sediment {f.transported_sediment}'
                             f', slope transport {g(f.slope_transport)} '
                             f'm/ka, drift {g(f.drift_speed)} m/ka '
                             f'(decay {g(f.drift_decay)} 1/m, ' +
                             ('up the slope)' if f.drift_direction ==
                              'up_slope' else
                              f'to {g(f.drift_direction)} deg)'))
            if f.transport_fraction > 0 and s.downslope_transport:
                if f.cellular:
                    extra.append(f'carried downslope '
                                 f'{g(f.transport_fraction)} as sediment '
                                 f'{f.transported_sediment}, gradient '
                                 f'{g(f.transport_gradient)} m/m, start drop '
                                 f'{g(f.start_drop)} m, carry-on chance '
                                 f'{g(f.carry_on_chance)}')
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
        return float(interpolate_value(s.insolation_curve, mid,
                                       s.insolation))

    def _initial_maps(self, s):
        shape = s.top.shape
        for name in map_names(self.cfg.platform):
            if name in s.carried:
                continue
            m = (self.state.astype(REAL) if name == 'CARB_OCCUPANT'
                 else np.zeros(shape, REAL))
            gw.write_grid(s.output, name, m)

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
        curve = cfg.time.sealevel_curve
        sb = float(interpolate_value(curve, t.begin, 0.0))
        se = float(interpolate_value(curve, t.end, 0.0))
        if self.ncell and step != self.moved and \
                step % ps.cellular_every == 0:
            self._move(s, se if ps.exposure_at == 'end' else sb)
            self.moved = step
        ins = self.insolation(t)
        tables = [pp.pelagic_table(f.extinction, f.saturation, ins)
                  if f.pelagic else (0.0, np.zeros(pp.TABLE))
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
        if ps.production_curve is not None:
            mid = float(t.begin) + 0.5 * dur
            grows *= float(interpolate_value(ps.production_curve, mid, 1.0))
        self.sea_now = se
        top = np.asarray(s.top, np.float64).ravel(order='F').copy()
        if ps.shallowest_production > 0:
            shallow = (0.5 * (sb + se) - top) < ps.shallowest_production
            for i, f in enumerate(ps.factories):
                if not f.pelagic:
                    grows[shallow, i] = 0.0
        produced = np.zeros((n, nf))
        most = pp.grow(top, sb, se, dur, grows, self.max_rate,
                       self.extinction, self.saturation, ins, self.pelagic,
                       dz, table, self.shape, produced)
        self.substeps = max(self.substeps, most)
        if ps.settling_half_life > 0:
            self._active(t, s, produced, sb, se)
        elif ps.downslope_transport:
            laid, amt = self._downslope(step, s, produced, se)
            if ps.statistics:
                self._record(step, s, amt, laid.sum(axis=1))
            if ps.seismic.on:
                self._section(t, s, laid, laid.sum(axis=1), se)
        elif ps.onshore_transport != 'none':
            laid = self._onshore(step, s, produced, se)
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
            s.env_maps[f'CARB_{f.name.upper()}'] = g(produced[:, i])
        if not np.all(np.isfinite(s.top)):
            i = int(np.argmax(~np.isfinite(s.top.ravel(order='F'))))
            return self.not_number(t, 'surface', i % nx, i // nx)
        return True

    def _lay_in_place(self, s, produced):
        ps = self.cfg.platform
        nx, ny = s.top.shape
        n = nx * ny
        p = Packed(s.columns)
        fresh = np.zeros((n, p.nsed), REAL)
        for i, f in enumerate(ps.factories):
            fresh[:, f.sediment - 1] += produced[:, i].astype(REAL)
        z = np.asarray(s.top, REAL).ravel(order='F').copy()
        _lay(p.sed, p.nlay, fresh, p.nsed, z)
        p.unpack()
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
        p = Packed(s.columns)
        fresh = np.zeros((n, p.nsed), REAL)
        for i, f in enumerate(F):
            fresh[:, f.sediment - 1] += kept[:, :, i].ravel(
                order='F').astype(REAL)
            fresh[:, f.transported_sediment - 1] += dep[:, :, i].ravel(
                order='F').astype(REAL)
        zz = np.asarray(s.top, REAL).ravel(order='F').copy()
        _lay(p.sed, p.nlay, fresh, p.nsed, zz)
        p.unpack()
        s.top[...] = zz.reshape((nx, ny), order='F')
        self.carried += moved.sum(axis=(0, 1)) * cs * cs
        s.env_maps['CARB_CARRIED'] = dep.sum(axis=2).astype(REAL)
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
        z = np.asarray(s.top, np.float64) + kept.sum(axis=2)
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
        p = Packed(s.columns)
        fresh = np.zeros((n, p.nsed), REAL)
        for i, f in enumerate(F):
            fresh[:, f.sediment - 1] += kept[:, :, i].ravel(
                order='F').astype(REAL)
            fresh[:, f.transported_sediment - 1] += dep[:, :, i].ravel(
                order='F').astype(REAL)
        zz = np.asarray(s.top, REAL).ravel(order='F').copy()
        _lay(p.sed, p.nlay, fresh, p.nsed, zz)
        p.unpack()
        s.top[...] = zz.reshape((nx, ny), order='F')
        self.carried += (moved - stuck).sum(axis=(0, 1)) * cs * cs
        s.env_maps['CARB_CARRIED'] = dep.sum(axis=2).astype(REAL)
        col = lambda a, i: a[:, :, i].ravel(order='F')
        laid = np.stack([col(kept + dep, i) for i in range(nf)], axis=1)
        amt = np.stack([col(kept, i) for i in range(nf)] +
                       [col(dep, i) for i in self.moving], axis=1)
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
        p = Packed(s.columns)
        nsed = p.nsed
        z = np.asarray(s.top, REAL).ravel(order='F').copy()
        if ps.breakdown_rate > 0:
            # each class of the platform goes back to the first factory
            # that lays it down (made or settled)
            owner = np.full(nsed, -1, np.int64)
            for i, f in enumerate(F):
                for c in (f.sediment - 1, f.transported_sediment - 1):
                    if owner[c] < 0:
                        owner[c] = i
            carb = owner >= 0
            wet = (0.5 * (sb + se) - z.astype(np.float64)) > 0
            need = np.where(wet, ps.breakdown_rate * dur, 0.0)
            taken = np.zeros((n, nsed))
            tr.take(p.sed, p.nlay, nsed, need, carb, taken)
            for c in np.nonzero(carb)[0]:
                src[owner[c]] += taken[:, c].reshape(
                    (nx, ny), order='F') / dur
            got = taken.sum(axis=1)
            self._got = got
            z = (z.astype(np.float64) - got).astype(REAL)
            self.broken += float(got.sum()) * cs ** 2
        eta = z.astype(np.float64).reshape((nx, ny), order='F')
        sea = 0.5 * (sb + se)
        lam = np.log(2.0) / float(ps.settling_half_life)
        wrap = (ps.edges_xy[0] == 'wrap', ps.edges_xy[1] == 'wrap')
        cmax = (self.loose.max(axis=(1, 2)) +
                src.max(axis=(1, 2)) / lam)  # bound on the loose layer
        m = tr.substeps(eta, sea, cmax, self.d, self.a, self.k, self.ex,
                        self.ey, cs, dur, wrap)
        # sub-steps no longer than the half-life, so that what moves and
        # what settles are resolved alike at any step length
        m = max(m, int(np.ceil(dur / float(ps.settling_half_life) - 1e-9)))
        self.moves = max(self.moves, m)
        h = dur / m
        settled = np.zeros((nf, nx, ny))
        work = np.empty_like(self.loose)
        for _ in range(m):
            tr.advect(self.loose, eta, sea, self.d, self.a, self.k, self.ex,
                      self.ey, cs, h, wrap, work)
            self.loose, work = work, self.loose
            tr.settle(self.loose, src, lam, h, eta, settled)
        fresh = np.zeros((n, nsed), REAL)
        for i, f in enumerate(F):
            fresh[:, f.transported_sediment - 1] += np.maximum(
                settled[i], 0.0).ravel(order='F').astype(REAL)
        _lay(p.sed, p.nlay, fresh, nsed, z)
        p.unpack()
        s.top[...] = z.reshape((nx, ny), order='F')
        self.settled += settled.sum(axis=(1, 2)) * cs ** 2
        s.env_maps['CARB_ACTIVE_LAYER'] = self.loose.sum(axis=0).astype(REAL)
        s.env_maps['CARB_SETTLED'] = settled.sum(axis=0).astype(REAL)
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

    def _move(self, s, sea):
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
        ca.move_full(self.state, self.priority, self.reach, self.survive,
                     self.colonise, allowed, active, depth,
                     float(ps.neighbour_depth_limit),
                     ca.mode_of(ps.edges_xy[0]), out, own,
                     ca.mode_of(ps.edges_xy[1]))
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
        if ps.settling_half_life > 0:
            cs2 = 0.0 if self.loose is None else float(self.loose.sum())
            self.say(f'  carbonate platform, active layer: taken back '
                     f'{format_g(self.broken / 1e9)} km3, settled '
                     f'{format_g(self.settled.sum() / 1e9)} km3, loose at '
                     f'the end {format_g(cs2 * self._cs2 / 1e9)} km3, at '
                     f'most {self.moves} transport sub-steps in a step')

        if ps.statistics:
            self._report_statistics()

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
