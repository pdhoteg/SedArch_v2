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
"""

from __future__ import annotations

import sys

import numpy as np

from ..core.grid_ops import interpolate_value
from ..core.packed import Packed
from ..io import grid_writer as gw
from ..io.numbers import format_g
from ..numerics import REAL
from ..paleoEnvironment.process import _lay
from ..processes.base import Process
from . import automaton as ca
from . import production as pp
from . import transport as tr


def map_names(s):
    out = ['CARB_OCCUPANT'] if s.cellular else []
    out += [f'CARB_{f.name.upper()}' for f in s.factories]
    if s.settling_half_life > 0:
        out += ['CARB_ACTIVE_LAYER', 'CARB_SETTLED']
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
        self.moves = 0                    # most transport sub-steps
        self._cs2 = 0.0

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
                self.say(f'    dry nodes: {s.on_exposure}')
            if s.neighbour_depth_limit > 0:
                self.say(f'    neighbours weighed by depth difference, '
                         f'limit {g(s.neighbour_depth_limit)} m')
        if s.production_curve is not None:
            self.say('    production curve in time')
        if s.settling_half_life > 0:
            self.say(f'    active layer: settling half-life '
                     f'{g(s.settling_half_life)} ka, breakdown '
                     f'{g(s.breakdown_rate)} m/ka')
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
        if self.state is None or self.state.shape != (nx, ny):
            self.state = (ca.start((nx, ny), self.ncell, ps.random_seed)
                          if self.ncell else np.zeros((nx, ny), np.int16))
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
            self._move(s, sb)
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
        top = np.asarray(s.top, np.float64).ravel(order='F').copy()
        produced = np.zeros((n, nf))
        most = pp.grow(top, sb, se, dur, grows, self.max_rate,
                       self.extinction, self.saturation, ins, self.pelagic,
                       dz, table, self.shape, produced)
        self.substeps = max(self.substeps, most)
        if ps.settling_half_life > 0:
            self._active(t, s, produced, sb, se)
        else:
            self._lay_in_place(s, produced)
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
        if ps.settling_half_life > 0:
            cs2 = 0.0 if self.loose is None else float(self.loose.sum())
            self.say(f'  carbonate platform, active layer: taken back '
                     f'{format_g(self.broken / 1e9)} km3, settled '
                     f'{format_g(self.settled.sum() / 1e9)} km3, loose at '
                     f'the end {format_g(cs2 * self._cs2 / 1e9)} km3, at '
                     f'most {self.moves} transport sub-steps in a step')
