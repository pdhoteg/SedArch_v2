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
"""The landformDynamics transport process (runs where stream power runs).

Each (sub-)step is split into `substeps`; in each: rain and flow routing,
river incision, the river load (lakes, floodplains, delivery to the sea),
offshore spreading and diffusion of the river sediment, creep. Maps of the
step: LD_DISCHARGE (m3/s at the end of the step), LD_RAIN (m/a, when the
rain varies over the land or in time), LD_EROSION and
LD_DEPOSITION (m taken off and laid down by the rivers and the offshore
spreading in the step).
"""

from __future__ import annotations

import sys

import numpy as np

from ..io.records import Record
from ..io.numbers import format_g
from ..numerics import REAL
from ..processes.base import Process, move_grid
from . import climate as cl
from . import creep as cr
from . import laws as lw
from . import offshore as of
from . import rivers as rv
from . import routing as ro
from .settings import EDGE_NAMES

SECONDS_PER_YEAR = 365.25 * 86400.0
MAPS = ('LD_DISCHARGE', 'LD_EROSION', 'LD_DEPOSITION')


def landform_on(s) -> bool:
    return bool(s.on)


def fill_initial(top, sea, edge):
    """top (nx, ny) with its land depressions filled (fill_initial_
    depressions); returns the filled map"""
    nx, ny = top.shape
    z = np.asarray(top, np.float64).ravel(order='F')
    f = ro.fill_surface(z, float(sea), int(edge), nx, ny)
    return f.reshape((nx, ny), order='F').astype(REAL)


class LandformDynamics(Process):
    def move_columns(self, src, state):
        super().move_columns(src, state)
        if self.change is not None and len(self.change) == len(src):
            self.change = self.change[src]

    name = 'landform dynamics'
    plunged = 0.0  # (class value: checkpoints written before it)
    overfilled = 0.0  # (class value: checkpoints written before it)

    def __init__(self, cfg, log=sys.stderr):
        super().__init__(cfg, log)
        self.eroded = 0.0
        self.to_sea = 0.0
        self.lost = 0.0
        self.crept = 0.0
        self.change = None  # last height change of the load-dependent laws
        self.unsettled = 0  # sub-steps whose heights did not settle
        self.plunged = 0.0  # river load carried off by hyperpycnal flows
        self.overfilled = 0.0  # offshore load laid above sea level (m3)

    def describe(self):
        s = self.cfg.landform
        g = format_g
        r, o, c = s.rivers, s.offshore, s.creep
        self.say(f'  landform dynamics: edge {EDGE_NAMES[s.edge]}, rain '
                 f'{g(s.rain)} m/a, {s.substeps} sub-step(s)')
        self.say(f'    rivers: erodibility {g(r.erodibility)}, exponents '
                 f'{g(r.area_exponent)} (area) {g(r.slope_exponent)} '
                 f'(slope), deposit {"yes" if r.deposit else "no"}, '
                 f'floodplain slope {g(r.floodplain_slope)} share '
                 f'{g(r.floodplain_share)}, lake fill limit '
                 f'{g(r.lake_fill_limit)} m')
        if r.law != lw.DETACHMENT:
            self.say(f'    erosion law {lw.LAW_NAMES[r.law]}: capacity '
                     f'{g(r.capacity_coefficient)} (P A)^'
                     f'{g(r.capacity_area_exponent)} S^'
                     f'{g(r.capacity_slope_exponent)} m3/a' +
                     (f', width {g(r.width_coefficient)} (P A)^'
                      f'{g(r.width_exponent)} m'
                      if r.law in lw.WIDTH_LAWS else '') +
                     ('; exponents -0.25 (area) -0.5 (slope)'
                      if r.law == lw.SALTATION else ''))
        if r.sediment_erodibility != 1 or r.active_layer > 0:
            self.say(f'    erodibility on deposits x '
                     f'{g(r.sediment_erodibility)}, active layer '
                     f'{g(r.active_layer)} m')
        self.say(f'    offshore: {o.passes} passes, pass share '
                 f'{g(o.pass_share)}, spreading diffusivity '
                 f'{g(o.spreading_diffusivity)} m2/ka; creep: land '
                 f'{g(c.land_diffusivity)}, sea floor '
                 f'{g(c.seafloor_diffusivity)} m2/ka' +
                 (f', limit slope {g(c.limit_slope)} (non-linear)'
                  if c.limit_slope > 0 else ''))
        if o.plunging_concentration > 0:
            self.say(f'    hyperpycnal flows: plunging at '
                     f'{g(o.plunging_concentration)} kg/m3 (load '
                     f'{g(o.load_density)} kg/m3), bypass slope '
                     f'{g(o.bypass_slope)}')
        if s.rain_periods or s.rain_per_km or s.rain_exponent:
            self.say(f'    rain: {len(s.rain_periods)} period(s), '
                     f'{g(s.rain_per_km)} m/a per km of height, erodibility '
                     f'x rain^{g(s.rain_exponent)}')
        o = s.orographic
        if o is not None:
            self.say(f'    orographic rain (Smith and Barstad 2004): wind '
                     f'{g(o.wind_speed)} m/s from {g(o.wind_azimuth)} deg, '
                     f'N {g(o.buoyancy_frequency)} 1/s, moisture height '
                     f'{g(o.moisture_scale_height)} m, times '
                     f'{g(o.condensation_time)} and {g(o.fallout_time)} s, '
                     f'Cw {g(o.uplift_sensitivity)} kg/m3, wet share '
                     f'{g(o.wet_share)}')

    def run(self, t, s) -> bool:
        from ..model.processes import mean_sea_level
        cfg = self.cfg
        st = cfg.landform
        sea = float(mean_sea_level(cfg.time.sealevel_curve, t.begin, t.end))
        nx, ny = s.top.shape
        n = nx * ny
        cs = float(REAL(s.cellside))
        area = cs * cs
        if not s.ld_discharge.size:
            for name in MAPS:
                setattr(s, name.lower(), np.zeros(s.top.shape, REAL))
            if cl.varies(st):
                s.ld_rain = np.zeros(s.top.shape, REAL)
            write_initial_maps(s)
        erosion = np.zeros(n)
        laid = np.zeros(n)
        z = np.asarray(s.top, np.float64).ravel(order='F').copy()
        layers = s.strata.store, s.strata.count
        base = s.strata.basement
        nsed = s.strata.nsed
        sub_ka = float(t.duration) / st.substeps
        rv_ = st.rivers
        q = np.zeros(n)
        rock = (np.asarray(s.rock_erodibility, np.float64).ravel(order='F')
                if s.rock_erodibility.size else None)
        detach = rv_.law == lw.DETACHMENT
        layered = rock is not None if not detach else (
            rock is not None or rv_.sediment_erodibility != 1 or
            rv_.active_layer > 0)
        fac = np.ones(n)
        if self.change is None or self.change.size != n:
            self.change = np.zeros(n)
        ones = np.ones(n)
        for j in range(st.substeps):
            tka = float(t.begin) + (j + 0.5) * sub_ka
            rain = cl.rain_field(st, tka, z, sea, nx, ny, cs)
            f = ro.fill_surface(z, sea, st.edge, nx, ny)
            rcv = np.empty(n, np.int64)
            dist = np.empty(n)
            ghost = np.empty(n)
            ro.receivers(f, z, sea, st.edge, nx, ny, cs, rcv, dist, ghost)
            order = ro.stack(f, z, sea)
            q = ro.discharge(order, rcv, rain * area, n)
            e = np.zeros(n)
            kk = cl.erodibility_field(rv_.erodibility, st.rain_exponent,
                                      rain)
            rock_kk = None
            if layered:
                if detach:
                    rock_kk = kk * (rock if rock is not None else ones)
                    lw.rock_factor(*layers,
                                   rock if rock is not None else ones,
                                   float(rv_.sediment_erodibility),
                                   float(rv_.active_layer), fac)
                    kk = kk * fac
                else:
                    kk = kk * rock
            to_sea = np.zeros((n, nsed), REAL)
            if detach:
                cover = None
                if layered:  # the deposits are cut first, then the rock
                    cover = np.empty(n)
                    lw.cover_depth(*layers, cover)
                rv.incise(order, rcv, dist, ghost, q, f, z, sea,
                          kk, float(rv_.area_exponent),
                          float(rv_.slope_exponent), sub_ka * 1000.0,
                          st.edge, nx, ny, e, cover, rock_kk)
                lost = rv.carry(order, rcv, dist, ghost, f, z, sea, e,
                                *layers, base, area, bool(rv_.deposit),
                                float(rv_.floodplain_slope),
                                float(rv_.floodplain_share),
                                float(rv_.lake_fill_limit), st.edge, nx, ny,
                                to_sea, erosion, laid)
            else:
                m, nn_ = (lw.SALTATION_EXPONENTS if rv_.law == lw.SALTATION
                          else (rv_.area_exponent, rv_.slope_exponent))
                lost, ok = lw.transport(
                    order, rcv, dist, ghost, f, z, sea, q, kk, float(m),
                    float(nn_), int(rv_.law),
                    float(rv_.capacity_coefficient),
                    float(rv_.capacity_area_exponent),
                    float(rv_.capacity_slope_exponent),
                    float(rv_.width_coefficient), float(rv_.width_exponent),
                    sub_ka * 1000.0, *layers, base, area,
                    bool(rv_.deposit), float(rv_.lake_fill_limit), st.edge,
                    nx, ny, to_sea, erosion, laid, self.change)
                self.unsettled += 0 if ok else 1
            self.lost += lost
            self.to_sea += float(to_sea.sum(dtype=np.float64)) * area
            fresh = np.zeros((n, nsed), REAL)
            h = z.copy()
            o = st.offshore
            if o.plunging_concentration > 0:
                pl, pg = of.plunge(to_sea, q, sub_ka * 1000.0, h, sea,
                                   float(o.plunging_concentration),
                                   float(o.load_density),
                                   float(o.bypass_slope), st.edge, nx, ny,
                                   cs)
                self.plunged += pl * area
                self.lost += pg * area
            gone, over = of.spread_down(h, to_sea, sea, int(o.passes),
                                        float(o.pass_share),
                                        float(st.routing_depth_limit),
                                        st.edge, nx, ny, cs, fresh)
            if over > 0:
                if not self.overfilled:
                    self.say(f'WARNING: landform dynamics at '
                             f'{float(t.end):g} ka: the '
                             'closed basin is full; the river load that no '
                             'longer fits under the sea is laid as a flat '
                             'fill above sea level')
                self.overfilled += over * area
            gone += of.diffuse_fresh(h, fresh, sea,
                                     float(o.spreading_diffusivity), sub_ka,
                                     st.edge, nx, ny, cs)
            self.lost += gone * area
            laid += fresh.sum(axis=1, dtype=np.float64)
            of.lay_down(fresh, *layers, z)
            c = st.creep
            moved, clost, _ = cr.creep(z, *layers, base, sea,
                                       float(c.land_diffusivity),
                                       float(c.seafloor_diffusivity),
                                       sub_ka, st.edge, nx, ny, cs,
                                       float(c.limit_slope))
            self.crept += moved
            self.lost += clost
        s.top[...] = z.reshape((nx, ny), order='F').astype(REAL)
        self.eroded += float(erosion.sum()) * area
        g = lambda a: a.reshape((nx, ny), order='F').astype(REAL)
        s.ld_discharge[...] = self.step_map(
            t, 'LD_DISCHARGE', g(q / SECONDS_PER_YEAR), mean=True)
        s.ld_erosion[...] = self.step_map(t, 'LD_EROSION', g(erosion))
        s.ld_deposition[...] = self.step_map(t, 'LD_DEPOSITION', g(laid))
        if s.ld_rain.size:
            s.ld_rain[...] = self.step_map(t, 'LD_RAIN', g(rain), mean=True)
        if not np.all(np.isfinite(s.top)):
            i = int(np.argmax(~np.isfinite(s.top.ravel(order='F'))))
            return self.not_number(t, 'surface', i % nx, i // nx)
        return True

    def report_totals(self):
        self.say(f'  landform dynamics: rivers eroded {self.eroded * 1e-9:g} '
                 f'km3 and brought {self.to_sea * 1e-9:g} km3 to the sea; '
                 f'creep moved {self.crept * 1e-9:g} km3; '
                 f'{self.lost * 1e-9:g} km3 left over the grid edges')
        if self.plunged:
            self.say(f'  landform dynamics: hyperpycnal flows carried '
                     f'{self.plunged * 1e-9:g} km3 of the river load down '
                     'the sea floor')
        if self.overfilled:
            self.say(f'  landform dynamics: WARNING: {self.overfilled * 1e-9:g}'
                     ' km3 of the river load was laid above sea level in a '
                     'full closed basin')
        if self.unsettled:
            self.say(f'  landform dynamics: the heights of the erosion law '
                     f'did not settle in {self.unsettled} sub-step(s); more '
                     'substeps would make them settle')


def write_initial_maps(s):
    """Zero maps for the initial state (when the result does not continue
    an earlier one)"""
    names = MAPS + (('LD_RAIN',) if s.ld_rain.size else ())
    for name in names:
        if name not in s.carried:
            s.writer.write(Record(name, np.zeros(s.top.shape, REAL)))
