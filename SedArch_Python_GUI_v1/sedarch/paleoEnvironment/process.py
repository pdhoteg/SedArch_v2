"""The paleoEnvironment process (runs after in-situ growth).

In each (sub-)step the producer populations of every node are advanced
over the step (producers.advance) from the depth, the slope, the wave
energy and the clastic input of the step, and their sediment and lime mud
are laid into the top layer. Maps of the step, for each producer NAME:
PRODUCER_NAME (population at the end, 0 to 1), SUITABILITY_NAME (0 to 1)
and PRODUCTION_NAME (m laid down); and LIME_MUD (m) when lime mud is made.
"""

from __future__ import annotations

import sys

import numpy as np

from ..core.grid_ops import interpolate_value
from ..core.packed import Packed, col_deposit_all
from ..core.sediment_column import SedColumn
from ..io import grid_writer as gw
from ..io.numbers import format_g
from ..numerics import REAL
from ..processes.base import Process
from ..processes.growth import _clastic
from .._jit import njit
from . import producers as pr


def environment_on(s) -> bool:
    return bool(s.on)


def map_names(s):
    out = []
    for p in s.producers:
        u = p.name.upper()
        out += [f'PRODUCER_{u}', f'SUITABILITY_{u}', f'PRODUCTION_{u}']
    if s.lime_mud_sediment:
        out.append('LIME_MUD')
    return out


def _made_classes(s, nsed):
    """Mask of the sediment classes the producers make (all provenance
    copies)"""
    made = np.zeros(nsed, np.bool_)
    ng = SedColumn.ngroup
    ids = [p.sediment for p in s.producers] + (
        [s.lime_mud_sediment] if s.lime_mud_sediment else [])
    for sid in ids:
        i = sid - 1
        if 0 <= i < nsed:
            for t in range(ng):
                made[i // ng * ng + t] = True
    return made


def clastic_thickness(columns, s, nx, ny):
    """Thickness (m) of the sediment the producers do not make"""
    p = Packed(columns)
    thick = np.zeros((nx, ny), REAL)
    _clastic(p.sed, p.nlay, p.nsed, _made_classes(s, p.nsed), nx, ny, thick)
    return thick


@njit
def _lay(sed, nlay, fresh, nsed, z):
    for c in range(fresh.shape[0]):
        if fresh[c].sum() > 0:
            z[c] += col_deposit_all(sed[c, nlay[c] - 1], fresh[c], nsed)


def _slope(top, cs):
    """Magnitude of the surface gradient (m/m), one-sided at the edges"""
    z = np.asarray(top, np.float64)
    gx = np.gradient(z, cs, axis=0) if z.shape[0] > 1 else np.zeros(z.shape)
    gy = np.gradient(z, cs, axis=1) if z.shape[1] > 1 else np.zeros(z.shape)
    return np.hypot(gx, gy)


class PaleoEnvironment(Process):
    name = 'paleo environment'

    def __init__(self, cfg, log=sys.stderr):
        super().__init__(cfg, log)
        s = cfg.environment
        P = s.producers
        npr = len(P)
        self.x = None  # (n, npr) populations
        self.before = None
        self.produced = np.zeros(npr)  # m3 per producer over the run
        self.mud_total = 0.0
        self.substeps = 0
        self.growth = np.array([p.growth_rate for p in P], np.float64)
        self.crowding = np.array([p.crowding for p in P], np.float64)
        self.full = np.array([p.carrying_capacity == 'full' for p in P],
                             np.bool_)
        self.death = np.array([p.death_rate for p in P], np.float64)
        self.production = np.array([p.production for p in P], np.float64)
        self.mud_production = np.array([p.mud_production for p in P],
                                       np.float64)
        self.mud_harm = np.array([p.mud_harm for p in P], np.float64)
        self.clastic_harm = np.array([p.clastic_harm for p in P], np.float64)
        self.critical = np.array([p.critical_clastic_rate for p in P],
                                 np.float64)
        self.seed = np.array([p.seed for p in P], np.float64)
        self.trap = np.zeros((npr, 4, 4))
        self.has = np.zeros((npr, 4), np.bool_)
        for i, p in enumerate(P):
            for k, key in enumerate(pr.FACTOR_KEYS):
                if key in p.factors:
                    self.trap[i, k] = p.factors[key]
                    self.has[i, k] = True
        self.effect = np.zeros((npr, npr))
        for a, b, rate in s.interactions:
            self.effect[a, b] += rate
        self.combine = pr.COMBINES[s.combine]

    def describe(self):
        s = self.cfg.environment
        g = format_g
        self.say(f'  paleo environment: {len(s.producers)} producer(s), '
                 f'factors combined by the {s.combine}' +
                 (f', lime mud as sediment {s.lime_mud_sediment}'
                  if s.lime_mud_sediment else ''))
        for p in s.producers:
            f = ', '.join(f'{k} ' + ' '.join(g(v) for v in p.factors[k])
                          for k in pr.FACTOR_KEYS if k in p.factors)
            self.say(f'    {p.name}: sediment {p.sediment}, growth '
                     f'{g(p.growth_rate)} 1/ka, crowding ' +
                     ('= growth (full capacity)'
                      if p.carrying_capacity == 'full'
                      else f'{g(p.crowding)} 1/ka') +
                     f', death {g(p.death_rate)} 1/ka, production '
                     f'{g(p.production)} m/ka, lime mud '
                     f'{g(p.mud_production)} m/ka, harm by mud '
                     f'{g(p.mud_harm)} and clastics {g(p.clastic_harm)} 1/m'
                     + (f', critical clastic rate '
                        f'{g(p.critical_clastic_rate)} m/ka'
                        if p.critical_clastic_rate > 0 else '') +
                     f', seed {g(p.seed)}; {f}')
        names = [p.name for p in s.producers]
        for a, b, rate in s.interactions:
            self.say(f'    {names[b]} on {names[a]}: {g(rate)} 1/ka')

    def prepare(self, t, s):
        nx, ny = s.top.shape
        self.before = clastic_thickness(s.columns, self.cfg.environment,
                                        nx, ny)

    def run(self, t, s) -> bool:
        cfg = self.cfg
        es = cfg.environment
        nx, ny = s.top.shape
        n = nx * ny
        npr = len(es.producers)
        if self.x is None or self.x.shape[0] != n:
            self.x = np.empty((n, npr))
            for i, p in enumerate(es.producers):
                self.x[:, i] = p.seed if p.initial is None else p.initial
        if not s.env_maps:
            write_initial_maps(s, es, self.x)
        dur = float(t.duration)
        if dur <= 0:
            return True
        curve = cfg.time.sealevel_curve
        sb = float(interpolate_value(curve, t.begin, 0.0))
        se = float(interpolate_value(curve, t.end, 0.0))
        f = lambda a: np.asarray(a, np.float64).ravel(order='F')
        top = f(s.top)
        depth = sb - top
        deepen = np.full(n, (se - sb) / dur)
        cs = float(s.cellside)
        slope = f(_slope(s.top, cs))
        energy = (f(s.wave_energy) if s.wave_energy.shape == s.top.shape
                  else np.zeros(n))
        now = clastic_thickness(s.columns, es, nx, ny)
        clastic = np.maximum(f(now) - f(self.before), 0.0) / dur
        produced = np.zeros((n, npr))
        mud = np.zeros(n)
        suit = np.zeros((n, npr))
        most = pr.advance(self.x, depth, deepen, slope, energy, clastic, dur,
                          self.growth, self.crowding, self.full, self.death,
                          self.production, self.mud_production, self.mud_harm,
                          self.clastic_harm, self.critical, self.seed,
                          self.trap, self.has, self.effect, self.combine,
                          produced, mud, suit)
        self.substeps = max(self.substeps, most)
        p = Packed(s.columns)
        fresh = np.zeros((n, p.nsed), REAL)
        for i, q in enumerate(es.producers):
            fresh[:, q.sediment - 1] += produced[:, i].astype(REAL)
        if es.lime_mud_sediment:
            fresh[:, es.lime_mud_sediment - 1] += mud.astype(REAL)
        z = np.asarray(s.top, REAL).ravel(order='F').copy()
        _lay(p.sed, p.nlay, fresh, p.nsed, z)
        p.unpack()
        s.top[...] = z.reshape((nx, ny), order='F')
        area = cs * cs
        self.produced += produced.sum(axis=0) * area
        self.mud_total += float(mud.sum()) * area
        g = lambda a: np.asarray(a, np.float64).reshape(
            (nx, ny), order='F').astype(REAL)
        for i, q in enumerate(es.producers):
            u = q.name.upper()
            s.env_maps[f'PRODUCER_{u}'] = g(self.x[:, i])
            s.env_maps[f'SUITABILITY_{u}'] = g(suit[:, i])
            s.env_maps[f'PRODUCTION_{u}'] = g(produced[:, i])
        if es.lime_mud_sediment:
            s.env_maps['LIME_MUD'] = g(mud)
        if not np.all(np.isfinite(s.top)):
            i = int(np.argmax(~np.isfinite(s.top.ravel(order='F'))))
            return self.not_number(t, 'surface', i % nx, i // nx)
        return True

    def report_totals(self):
        es = self.cfg.environment
        parts = ', '.join(f'{p.name} {self.produced[i] * 1e-9:g}'
                          for i, p in enumerate(es.producers))
        self.say(f'  paleo environment: produced (km3) {parts}' +
                 (f'; lime mud {self.mud_total * 1e-9:g}'
                  if es.lime_mud_sediment else '') +
                 f'; at most {self.substeps} sub-steps at a node in a step')


def write_initial_maps(s, es, x):
    """Maps of the initial state (when the result does not continue an
    earlier one): the initial populations, zero elsewhere"""
    shape = s.top.shape
    for i, p in enumerate(es.producers):
        u = p.name.upper()
        for name, v in ((f'PRODUCER_{u}', x[:, i]),
                        (f'SUITABILITY_{u}', None),
                        (f'PRODUCTION_{u}', None)):
            if name in s.carried:
                continue
            m = (np.zeros(shape, REAL) if v is None else
                 np.asarray(v, np.float64).reshape(shape, order='F')
                 .astype(REAL))
            gw.write_grid(s.output, name, m)
    if es.lime_mud_sediment and 'LIME_MUD' not in s.carried:
        gw.write_grid(s.output, 'LIME_MUD', np.zeros(shape, REAL))
