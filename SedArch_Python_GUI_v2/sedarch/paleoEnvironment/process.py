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
"""The paleoEnvironment process (runs after the pelagic rain).

With [paleoEnvironment.water] each step first solves the steady fields
of the step (fields.py): the water flow from the inflows to the open
edges, the sediment the inflows carry in suspension (laid where it
settles), the salinity and the nutrients; the light at the bed and the
temperature follow from them and the depth. Then the producer
populations of every node are advanced
over the step (producers.advance) from the depth, the slope, the wave
energy and the clastic input of the step, and their sediment and lime mud
are laid into the top layer. Maps of the step, for each producer NAME:
PRODUCER_NAME (population at the end, 0 to 1), SUITABILITY_NAME (0 to 1)
and PRODUCTION_NAME (m laid down); and LIME_MUD (m) when lime mud is made.
With carry_lime_mud the lime mud goes into suspension and settles where
the flow lets it. Maps of the fields: ENV_FLOW_SPEED, ENV_FLOW_X,
ENV_FLOW_Y (m/s), ENV_SUSPENDED (kg/m3), ENV_SETTLED (m laid from
suspension), and as given ENV_LIGHT (share at the bed), ENV_ENERGY (of
the waves), ENV_TEMPERATURE, ENV_SALINITY, ENV_NUTRIENTS, ENV_OXYGEN.
"""

from __future__ import annotations

import sys

import numpy as np

from ..core.strata import lay_column
from ..io.records import Record
from ..io.numbers import format_g
from ..numerics import REAL
from ..processes.base import Process, move_grid
from .._jit import njit
from . import fields as fl
from . import producers as pr


def environment_on(s) -> bool:
    return bool(s.on)


def map_names(s, cfg=None):
    out = []
    for p in s.producers:
        u = p.name.upper()
        out += [f'PRODUCER_{u}', f'SUITABILITY_{u}', f'PRODUCTION_{u}']
    if s.lime_mud_sediment:
        out.append('LIME_MUD')
    return out + field_names(s, cfg)


def field_names(s, cfg=None):
    """Maps of the environment fields"""
    if not s.fields_on:
        return []
    out = ['ENV_FLOW_SPEED', 'ENV_FLOW_X', 'ENV_FLOW_Y']
    if s.suspension is not None:
        out += ['ENV_SUSPENDED', 'ENV_SETTLED']
    if s.light is not None:
        out.append('ENV_LIGHT')
    if cfg is not None and cfg.waves:
        out.append('ENV_ENERGY')
    if s.temperature is not None:
        out.append('ENV_TEMPERATURE')
    if s.salinity is not None:
        out.append('ENV_SALINITY')
    if s.nutrients is not None:
        out.append('ENV_NUTRIENTS')
    if cfg is not None and organic_used(s):
        out.append('ENV_OXYGEN')
    return out


def organic_used(s):
    return any('oxygen' in p.factors for p in s.producers)


def _made_classes(s, nsed, ng):
    """Mask of the sediment classes the producers make (all their ng
    provenance copies)"""
    made = np.zeros(nsed, np.bool_)
    ids = [p.sediment for p in s.producers] + (
        [s.lime_mud_sediment] if s.lime_mud_sediment else [])
    for sid in ids:
        i = sid - 1
        if 0 <= i < nsed:
            for t in range(ng):
                made[i // ng * ng + t] = True
    return made


def clastic_thickness(strata, s):
    """Thickness (m) of the sediment the producers do not make, (nx, ny)"""
    other = ~_made_classes(s, strata.nsed, strata.ncopy)
    return strata.deposit()[:, :, other].sum(axis=2).astype(REAL)


@njit
def _lay(store, count, fresh, z):
    for c in range(fresh.shape[0]):
        if fresh[c].sum() > 0:
            z[c] += lay_column(store[c], count, fresh[c])


def lay_fresh(strata, fresh, z):
    """Add fresh (columns, sediments; m) to the top layers and to the
    surface z (one value per column)"""
    _lay(strata.store, strata.count, fresh, z)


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
        # harm (1/ka per kg/m3) of each suspended sediment to each producer
        q = s.suspension
        nd = len(q.settling_velocity) if q is not None else 0
        self.susp_harm = np.zeros((nd, npr))
        for i, p in enumerate(P):
            h = p.suspended_harm
            if h:
                self.susp_harm[:, i] = h[0] if len(h) == 1 else h
        self.harm = None
        self.trap = np.zeros((npr, pr.NF, 4))
        self.has = np.zeros((npr, pr.NF), np.bool_)
        for i, p in enumerate(P):
            for k, key in enumerate(pr.FACTOR_KEYS):
                if key in p.factors:
                    self.trap[i, k] = p.factors[key]
                    self.has[i, k] = True
        self.effect = np.zeros((npr, npr))
        for a, b, rate in s.interactions:
            self.effect[a, b] += rate
        self.combine = pr.COMBINES[s.combine]
        self.supplied = None    # kg per sediment over the run
        self.settled = None     # kg per sediment laid from suspension
        self.capped = 0.0       # kg not laid for want of room
        self.mud_settled = 0.0  # m3 of lime mud laid from suspension
        self.mud_out = 0.0      # m3 of lime mud carried out
        self.mud_cut = 0.0      # m3 of lime mud not laid for want of room
        self.lost = 0.0         # m3 of inflow water with no way out
        self.iters = 0          # most solver iterations in a step
        self.failed = 0         # solves that did not converge
        self.speed = None       # flow speed of the step (m/s), for the mud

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
        if s.fields_on:
            w = s.water
            self.say(f'    water: open edges {", ".join(w.open_edges)}, '
                     f'mixing {g(w.mixing)} m2/a x exp(-{g(w.mixing_decay)} '
                     f'depth), dispersivity {g(w.dispersivity)} m, '
                     f'evaporation {g(w.evaporation)} m/a, no flow '
                     f'within {g(w.min_depth)} m of the surface; '
                     f'{len(s.inflows)} inflow(s)' +
                     (f'; far-field current {g(w.far_field_speed)} m/s to '
                      f'{g(w.far_field_azimuth)} deg'
                      if w.far_field_speed > 0 else ''))
            for f in s.inflows:
                self.say(f'    inflow at {g(f.x)}, {g(f.y)} m: '
                         f'{g(f.discharge)} m3/s' +
                         (', sediment ' + ' '.join(g(a) for a in
                                                   f.sediment_supply) +
                          ' kg/s' if f.sediment_supply else ''))
            q = s.suspension
            if q is not None:
                self.say('    suspension: settling ' +
                         ' '.join(g(a) for a in q.settling_velocity) +
                         ' m/day, critical speed ' +
                         ' '.join(g(a) for a in q.critical_velocity) +
                         f' m/day, deposit {g(q.dry_density)} kg/m3' +
                         (', lime mud carried' if q.carry_lime_mud else ''))
            if s.light is not None:
                self.say(f'    light: attenuation '
                         f'{g(s.light.water_attenuation)} 1/m + '
                         f'{g(s.light.sediment_attenuation)} 1/m per kg/m3')

    def prepare(self, t, s):
        nx, ny = s.top.shape
        self.before = clastic_thickness(s.strata,
                                        self.cfg.environment)

    def move_columns(self, src, state):
        super().move_columns(src, state)
        if self.x is not None and len(self.x) == len(src):
            self.x = self.x[src]
        if self.before is not None:
            move_grid(self.before, src)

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
            write_initial_maps(s, es, self.x, cfg)
        dur = float(t.duration)
        if dur <= 0:
            return True
        curve = cfg.time.sealevel_curve
        sb = float(curve(t.begin))
        se = float(curve(t.end))
        f = lambda a: np.asarray(a, np.float64).ravel(order='F')
        top = f(s.top)
        depth = sb - top
        deepen = np.full(n, (se - sb) / dur)
        cs = float(s.cellside)
        slope = f(_slope(s.top, cs))
        energy = (f(s.wave_energy) if s.wave_energy.shape == s.top.shape
                  else np.zeros(n))
        envs = np.zeros((n, pr.NF))
        envs[:, pr.SLOPE] = slope
        envs[:, pr.ENERGY] = energy
        flow = None
        if es.fields_on:
            flow = self.fields(t, s, sb, envs)
            top = f(s.top)
            depth = sb - top
        now = clastic_thickness(s.strata, es)
        clastic = np.maximum(f(now) - f(self.before), 0.0) / dur
        envs[:, pr.CLASTIC] = clastic
        if organic_used(es) and s.oxygen.shape == s.top.shape:
            envs[:, pr.OXYGEN] = f(s.oxygen)
        harm = (self.harm if self.harm is not None and es.fields_on
                else np.zeros((n, npr)))
        produced = np.zeros((n, npr))
        mud = np.zeros(n)
        suit = np.zeros((n, npr))
        most = pr.advance(self.x, depth, deepen, envs, dur, self.growth,
                          self.crowding, self.full, self.death,
                          self.production, self.mud_production, self.mud_harm,
                          self.clastic_harm, harm, self.critical,
                          self.seed, self.trap, self.has, self.effect,
                          self.combine, produced, mud, suit)
        self.substeps = max(self.substeps, most)
        fresh = np.zeros((n, s.strata.nsed), REAL)
        for i, q in enumerate(es.producers):
            fresh[:, q.sediment - 1] += produced[:, i].astype(REAL)
        made_mud = mud.copy()
        if es.lime_mud_sediment and flow is not None and \
                es.suspension.carry_lime_mud:
            mud = self.carry_mud(flow, s, sb, produced, mud, dur)
        if es.lime_mud_sediment:
            fresh[:, es.lime_mud_sediment - 1] += mud.astype(REAL)
        z = np.asarray(s.top, REAL).ravel(order='F').copy()
        lay_fresh(s.strata, fresh, z)
        s.top[...] = z.reshape((nx, ny), order='F')
        area = cs * cs
        self.produced += produced.sum(axis=0) * area
        self.mud_total += float(made_mud.sum()) * area
        g = lambda a: np.asarray(a, np.float64).reshape(
            (nx, ny), order='F').astype(REAL)
        for i, q in enumerate(es.producers):
            u = q.name.upper()
            s.env_maps[f'PRODUCER_{u}'] = g(self.x[:, i])
            s.env_maps[f'SUITABILITY_{u}'] = g(suit[:, i])
            s.env_maps[f'PRODUCTION_{u}'] = self.step_map(
                t, f'PRODUCTION_{u}', g(produced[:, i]))
        if es.lime_mud_sediment:
            s.env_maps['LIME_MUD'] = self.step_map(t, 'LIME_MUD', g(made_mud))
        if es.suspension is not None and 'ENV_SETTLED' in s.env_maps:
            for key, mean in (('ENV_SETTLED', False), ('ENV_SUSPENDED', True)):
                s.env_maps[key] = self.step_map(t, key, s.env_maps[key], mean)
        if not np.all(np.isfinite(s.top)):
            i = int(np.argmax(~np.isfinite(s.top.ravel(order='F'))))
            return self.not_number(t, 'surface', i % nx, i // nx)
        return True

    # ------------------------------------------------------------ fields

    def _inflow_nodes(self, wet, cs):
        """Nearest node of wet of each inflow (None if there is none)"""
        nx, ny = wet.shape
        wi, wj = np.nonzero(wet)
        out = []
        for f in self.cfg.environment.inflows:
            i = min(max(int(round(f.x / cs)), 0), nx - 1)
            j = min(max(int(round(f.y / cs)), 0), ny - 1)
            if not wet[i, j]:
                if wi.size == 0:
                    out.append(None)
                    continue
                k = int(np.argmin((wi - i) ** 2 + (wj - j) ** 2))
                i, j = int(wi[k]), int(wj[k])
            out.append((i, j))
        return out

    def _solved(self, it):
        self.iters = max(self.iters, abs(it))
        if it < 0:
            self.failed += 1

    def fields(self, t, s, sea, envs):
        """Solve the fields of the step, lay the sediment that settles from
        suspension and fill the factor table envs (n, NF)"""
        es = self.cfg.environment
        nx, ny = s.top.shape
        cs = float(s.cellside)
        area = cs * cs
        dur_s = float(t.duration) * 1000.0 * fl.YEAR
        f = lambda a: np.asarray(a, np.float64).ravel(order='F')
        W = sea - np.asarray(s.top, np.float64)
        w = es.water
        wet = W > 0.0
        deep = W > w.min_depth  # inflows go to water joined to the sea
        nodes = self._inflow_nodes(
            fl.connected_to_open(deep, fl.open_nodes(deep, w.open_edges))[0],
            cs)
        keep = [(k, q) for k, q in enumerate(nodes) if q is not None]
        flow = fl.Flow(W, cs, w.open_edges, [q for _, q in keep],
                       [es.inflows[k].discharge for k, _ in keep],
                       w.evaporation, w.mixing, w.mixing_decay,
                       w.dispersivity, w.min_depth, w.far_field_speed,
                       w.far_field_azimuth)
        self._solved(flow.iterations)
        self.lost += (flow.lost + sum(f_.discharge for f_, q in
                                      zip(es.inflows, nodes) if q is None)) \
            * dur_s
        vx, vy = flow.vx.copy(), flow.vy.copy()
        if s.current_x.shape == s.top.shape:  # wave-driven currents
            vx += s.current_x
            vy += s.current_y
        speed = np.hypot(vx, vy)
        if s.tide_velocity.shape == s.top.shape:  # tides: rms of the peak
            speed = np.hypot(speed, np.asarray(s.tide_velocity) / np.sqrt(2))
        speed = np.where(flow.wet, speed, 0.0)
        self.speed = speed
        m = s.env_maps
        R = lambda a: np.asarray(a).astype(REAL)
        m['ENV_FLOW_SPEED'] = R(speed)
        m['ENV_FLOW_X'] = R(np.where(flow.wet, vx, 0.0))
        m['ENV_FLOW_Y'] = R(np.where(flow.wet, vy, 0.0))
        envs[:, pr.SPEED] = f(speed)
        csum = np.zeros((nx, ny))
        q = es.suspension
        if q is not None:
            nsed = len(q.settling_velocity)
            if self.supplied is None:
                self.supplied = np.zeros(nsed)
                self.settled = np.zeros(nsed)
            thick = np.zeros((nsed, nx, ny))
            room = np.maximum(W, 0.0)
            harm = np.zeros((nx * ny, self.susp_harm.shape[1]))
            self.harm = harm
            for k in range(nsed):
                src = np.zeros((nx, ny))
                for (j, node) in keep:
                    sup = es.inflows[j].sediment_supply
                    if sup and sup[k] > 0:
                        src[node] += sup[k]
                total = float(src.sum())
                if total <= 0 or q.settling_velocity[k] <= 0:
                    continue
                self.supplied[k] += total * dur_s
                rate = self._settling(k, speed, flow.wet)
                c, thick[k], cut = self._settle(flow, rate, src, room, dur_s,
                                                q.dry_density)
                self.capped += cut
                room = np.maximum(room - thick[k], 0.0)
                csum += c
                harm += np.outer(f(c), self.susp_harm[k])
            self.settled += thick.sum(axis=(1, 2)) * area * q.dry_density
            fresh = np.zeros((nx * ny, s.strata.nsed), REAL)
            for k in range(nsed):
                fresh[:, k] = f(thick[k]).astype(REAL)
            z = f(s.top).astype(REAL)
            lay_fresh(s.strata, fresh, z)
            s.top[...] = z.reshape((nx, ny), order='F')
            m['ENV_SUSPENDED'] = R(csum)
            m['ENV_SETTLED'] = R(thick.sum(axis=0))
            envs[:, pr.SUSPENDED] = f(csum)
            W = sea - np.asarray(s.top, np.float64)
        if es.light is not None:
            k = es.light.water_attenuation + \
                es.light.sediment_attenuation * csum
            envs[:, pr.LIGHT] = f(k)
            m['ENV_LIGHT'] = R(np.exp(-k * np.maximum(W, 0.0)))
        if self.cfg.waves:
            m['ENV_ENERGY'] = R(s.wave_energy if s.wave_energy.shape ==
                                s.top.shape else np.zeros((nx, ny)))
        tp = es.temperature
        if tp is not None:
            add = (float(tp.time_curve(t.begin))
                   if tp.time_curve is not None else 0.0)
            temp = np.interp(np.maximum(W, 0.0), tp.depths, tp.values) + add
            envs[:, pr.TEMPERATURE] = f(temp)
            m['ENV_TEMPERATURE'] = R(np.where(wet, temp, 0.0))
        for key, col in (('salinity', pr.SALINITY),
                         ('nutrients', pr.NUTRIENTS)):
            sea_value = getattr(es, key)
            if sea_value is None:
                continue
            src = np.zeros((nx, ny))
            for (j, node) in keep:
                src[node] += es.inflows[j].discharge * \
                    getattr(es.inflows[j], key)
            sink = np.zeros((nx, ny))
            if key == 'nutrients' and es.uptake_rate > 0:
                sink = es.uptake_rate / fl.YEAR * np.maximum(W, 0.0) * area
            c, it = flow.solve(flow.flowing, sea_value, sink, src)
            self._solved(it)
            # water too shallow to flow, or cut off from the flowing water,
            # takes the value of the nearest flowing water
            if flow.flowing.any():
                c, _ = fl.spread(c, flow.flowing, np.ones_like(wet))
            else:
                c = np.full_like(c, sea_value)
            c = np.where(wet, c, 0.0)
            envs[:, col] = f(c)
            m['ENV_' + key.upper()] = R(c)
        if organic_used(es):
            m['ENV_OXYGEN'] = R(s.oxygen if s.oxygen.shape == s.top.shape
                                else np.ones((nx, ny)))
        return flow

    def _settle(self, flow, rate, src, room, dur_s, density):
        """Steady concentration of a sediment settling at rate (m/s) and
        what it lays (m) within the room (m) of each node: where the
        deposit would pass the room the settling is cut to fill it and the
        rest is carried on (re-solved, at most 4 times). Returns (C, laid,
        kg not laid for want of room)"""
        area = flow.area
        rate = rate.copy()
        c = None
        for _ in range(4):
            c, it = flow.solve(flow.wet, 0.0, rate * area, src, start=c)
            self._solved(it)
            laid = rate * c * dur_s / density
            over = laid > room * (1 + 1e-9)
            if not over.any():
                return c, laid, 0.0
            rate = np.where(over, rate * room / np.maximum(laid, 1e-300),
                            rate)
        laid = rate * c * dur_s / density
        cut = np.minimum(laid, room)
        return c, cut, float((laid - cut).sum()) * area * density

    def _settling(self, k, speed, wet):
        """Settling velocity (m/s) of sediment k at the flow speed: v_s (v_c
        - v) / v_c, 0 above v_c (Bitzer and Salas 2002, eqs. 14-15)"""
        q = self.cfg.environment.suspension
        vs = q.settling_velocity[k] / fl.DAY
        vc = q.critical_velocity[k] / fl.DAY
        return np.where(wet, vs * np.clip((vc - speed) / vc, 0.0, 1.0), 0.0)

    def carry_mud(self, flow, s, sea, produced, mud, dur):
        """Put the lime mud made in the step into suspension and lay it
        where it settles; returns the thickness laid (n)"""
        es = self.cfg.environment
        q = es.suspension
        nx, ny = s.top.shape
        cs = float(s.cellside)
        area = cs * cs
        dur_s = dur * 1000.0 * fl.YEAR
        made = mud.reshape((nx, ny), order='F')
        k = es.lime_mud_sediment - 1
        if q.settling_velocity[k] <= 0 or made.sum() <= 0:
            return mud
        src = made * q.dry_density * area / dur_s
        rate = self._settling(k, self.speed, flow.wet)
        # room left after the producers
        top = np.asarray(s.top, np.float64) + \
            produced.sum(axis=1).reshape((nx, ny), order='F')
        room = np.maximum(sea - top, 0.0)
        c, laid, cut = self._settle(flow, rate, src, room, dur_s,
                                    q.dry_density)
        self.mud_settled += float(laid.sum()) * area
        self.mud_cut += cut / q.dry_density
        self.mud_out += float(made.sum() - laid.sum()) * area - \
            cut / q.dry_density
        if 'ENV_SETTLED' in s.env_maps:
            s.env_maps['ENV_SETTLED'] = (s.env_maps['ENV_SETTLED'] +
                                         laid.astype(REAL))
            s.env_maps['ENV_SUSPENDED'] = (s.env_maps['ENV_SUSPENDED'] +
                                           c.astype(REAL))
        return laid.ravel(order='F')

    def report_totals(self):
        es = self.cfg.environment
        parts = ', '.join(f'{p.name} {self.produced[i] * 1e-9:g}'
                          for i, p in enumerate(es.producers))
        self.say(f'  paleo environment: produced (km3) {parts}' +
                 (f'; lime mud {self.mud_total * 1e-9:g}'
                  if es.lime_mud_sediment else '') +
                 f'; at most {self.substeps} sub-steps at a node in a step')
        if not es.fields_on:
            return
        g = format_g
        if self.supplied is not None:
            out = self.supplied - self.settled
            self.say('  paleo environment: suspension (t) supplied ' +
                     ' '.join(g(a * 1e-3) for a in self.supplied) +
                     ', settled ' + ' '.join(g(a * 1e-3)
                                             for a in self.settled) +
                     ', carried out ' + ' '.join(g(a * 1e-3) for a in out) +
                     (f' (of which {g(self.capped * 1e-3)} found no room)'
                      if self.capped > 1e-9 * self.supplied.sum() else ''))
        if es.suspension is not None and es.suspension.carry_lime_mud:
            self.say(f'  paleo environment: lime mud carried (km3): settled '
                     f'{g(self.mud_settled * 1e-9)}, carried out '
                     f'{g(self.mud_out * 1e-9)}' +
                     (f' (of which {g(self.mud_cut * 1e-9)} found no room)'
                      if self.mud_cut > 1e-9 * (self.mud_settled +
                                                self.mud_out) else ''))
        self.say(f'  paleo environment: at most {self.iters} solver '
                 'iterations in a step' +
                 (f'; {self.failed} solves did not converge'
                  if self.failed else '') +
                 (f'; {g(self.lost * 1e-9)} km3 of inflow had no way to the '
                  'open sea' if self.lost else ''))


def write_initial_maps(s, es, x, cfg=None):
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
            s.writer.write(Record(name, m))
    if es.lime_mud_sediment and 'LIME_MUD' not in s.carried:
        s.writer.write(Record('LIME_MUD', np.zeros(shape, REAL)))
    for name in field_names(es, cfg):
        if name not in s.carried:
            s.writer.write(Record(name, np.zeros(shape, REAL)))
