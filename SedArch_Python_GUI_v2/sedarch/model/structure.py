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
"""Structure: vertical tectonics, faults (with lateral motion of the
columns), salt flow, thermal subsidence and flexure.

The structure changes the TECTONICS map, which the surface includes. By
default it runs once at the end of each step ([structure] order "end",
one sub-step); otherwise each step is divided into sub-steps and the
structure moves at the start or the end of each.
"""

from __future__ import annotations

import sys

import numpy as np

from ..core.grid_ops import interpolate_value
from ..errors import InputError
from ..io import grid_writer as gw
from ..io.numbers import format_g
from ..numerics import REAL
from ..core.packed import Packed
from ..processes.faults import (FaultSet, fold_columns, fold_horizon)
from ..processes.horizontal_motion import HorizontalMotion, motion_on
from ..processes.isostasy import (Flexure, Plate, ThermalSubsidence,
                                  flexure_on, general_plate,
                                  thermal_on)
from ..processes.salt import SaltFlow, salt_on
from ..processes.tectonics import update_tectonics


def _empty():
    return np.zeros((0, 0), REAL)


class Structure:
    def __init__(self):
        self.cfg = None
        self.faults = FaultSet()
        self.tect_on = self.faults_on = self.lateral_on = False
        self.motion_on = False
        self.motion = None
        self.flexure_on = self.thermal_on = False
        self.first_ = False
        self.substeps_ = 1
        self.fold_ = False  # fold_layers
        self.stack_ = False  # stack_thrusts
        self.buried = _empty()  # sediment buried under thrusts (m)
        self.flexure = None
        self.thermal = None
        self.step_throw = _empty()
        self.flex_before = _empty()
        self.thermal_before = _empty()
        self.flex = _empty()
        self.flex_top0 = _empty()
        self.flex_water0 = _empty()
        self.flex_tect0 = _empty()
        self.thermal_subs = _empty()
        self.salt_on = False
        self.salt = SaltFlow()
        self.salt_top0 = _empty()  # initial surface without the tectonics
        self.salt_roof = _empty()  # overburden on the salt (m)

    def setup(self, cfg, state, continued, log=sys.stderr):
        """Raises InputError"""
        self.cfg = cfg
        nx, ny = state.top.shape
        self.tect_on = len(cfg.tectonics) > 0
        if self.tect_on:
            print(f'Tectonics: {len(cfg.tectonics)} group(s)', file=log)
            for i, g in enumerate(cfg.tectonics):
                text = f'  group {i + 1}: factor {format_g(g.factor)}'
                if len(g.time_curve):
                    text += f', {len(g.time_curve)} time curve point(s)'
                print(text, file=log)
        if not self.faults.build(cfg.faults, nx, ny, state.cellside, log,
                                 cfg.thrust_seq):
            raise InputError('invalid [[fault]]')
        if self.faults.size() > 0:
            print(f'Faults: {self.faults.size()}', file=log)
            self.faults.print(log)
        self.faults_on = self.faults.active()
        self.lateral_on = self.faults_on and self.faults.lateral()
        sc = cfg.structure
        self.fold_ = bool(sc.fold_layers)
        self.stack_ = bool(sc.stack_thrusts)
        if (self.fold_ or self.stack_) and not self.faults_on:
            raise InputError('[structure]: fold_layers and stack_thrusts '
                             'need faults ([[fault]] with a slip rate)')
        if self.stack_ and not self.lateral_on:
            raise InputError('[structure]: stack_thrusts needs lateral '
                             'motion (lateral = true on the thrusts)')
        if self.fold_ and not sc.fold_depth_step > 0:
            raise InputError('[structure]: fold_depth_step must be above 0')
        self.faults.set_depth_step(sc.fold_depth_step)
        self.faults.set_stacking(self.stack_)
        if self.fold_:
            print('Structure: buried layers fold with the fault profiles '
                  f'(depth step {format_g(sc.fold_depth_step)} m)', file=log)
        if self.stack_:
            print('Structure: thrusts carry their hanging wall over the '
                  'footwall (FAULT_BURIED)', file=log)
        order = cfg.structure.order
        nsub = REAL(cfg.structure.substeps)
        if order not in (0, 1) or nsub < 1 or nsub != np.floor(nsub):
            raise InputError('[structure]: order must be "end" or "start" '
                             'and substeps a whole number of 1 or more')
        self.first_ = order == 1
        self.substeps_ = int(nsub)
        if self.split():
            print(f'Structure: at the {"start" if self.first_ else "end"} '
                  f'of each step, {self.substeps_} sub-step'
                  f'{"s" if self.substeps_ > 1 else ""} per step', file=log)
        self.motion_on = motion_on(cfg.horizontal_motion)
        if self.motion_on:
            self.motion = HorizontalMotion(cfg.horizontal_motion,
                                           state.cellside, nx, ny, log)
        f = cfg.flexure
        self.flexure_on = flexure_on(f)
        self.thermal_on = thermal_on(cfg.thermal)
        self.general = self.flexure_on and general_plate(f)
        if self.general:
            t0 = float(state.time)
            t1 = t0 + float(cfg.time.step_duration) * \
                float(cfg.time.step_count)
            self.flexure = Plate(f, state.cellside, nx, ny, t0, t1, log)
            self.flex_q = np.zeros(state.top.shape, np.float64)
            self.flex_time = None  # time of the last update
        elif self.flexure_on:
            self.flexure = Flexure(f, state.cellside, nx, ny, log)
        if self.thermal_on:
            self.thermal = ThermalSubsidence(
                cfg.thermal, self.flexure_on, f.mantle_density,
                f.water_density, nx, ny, log)
        self.salt_on = salt_on(cfg.salt)
        if self.salt_on:
            self.salt.setup(cfg.salt, state.cellside, nx, ny,
                            state.carried_salt_thickness,
                            state.carried_salt_roof, log)
            tect = state.tectonics
            self.salt_top0 = state.top.copy() if not tect.size else \
                state.top - tect
            self.salt_roof = self.salt.overburden(
                np.zeros(state.top.shape, REAL))
        if self.on() and not state.tectonics.size and continued:
            raise InputError(
                'tectonics, faults, flexure and thermal subsidence need the '
                'TECTONICS map of the result continued from; run that stage '
                'with a [[tectonics]] group (factor = 0 will do)')

        def carried(g, on):
            if g is not None and g.shape == state.top.shape:
                return np.array(g, REAL)
            return np.zeros(state.top.shape, REAL) if on else _empty()

        self.flex_before = carried(state.carried_flexure, self.flexure_on)
        self.thermal_before = carried(state.carried_thermal,
                                      self.thermal_on)
        top, tect = state.top, state.tectonics
        if self.flexure_on:
            self.flex = np.zeros(top.shape, REAL)
            self.flex_top0 = top.copy() if not tect.size else top - tect
            sea0 = interpolate_value(cfg.time.sealevel_curve, state.time)
            self.flex_water0 = np.clip(REAL(sea0) - top, REAL(0),
                                       np.finfo(REAL).max).astype(REAL)
            self.flex_tect0 = np.zeros(top.shape, REAL) if not tect.size \
                else tect.copy()
        if self.thermal_on:
            self.thermal_subs = np.zeros(top.shape, REAL)

    def on(self) -> bool:
        return self.tect_on or self.faults_on or self.flexure_on or \
            self.thermal_on or self.salt_on or self.motion_on

    def split(self) -> bool:
        return self.first_ or self.substeps_ > 1

    def first(self) -> bool:
        return self.first_

    def substeps(self) -> int:
        return self.substeps_

    def lateral(self) -> bool:
        return self.lateral_on or self.motion_on

    def fold_layers(self) -> bool:
        return self.fold_

    def begin_step(self):
        self.step_throw = _empty()

    def parts(self):
        names = []
        if self.tect_on:
            names.append('tectonics')
        if self.faults_on:
            names.append('faults, with lateral motion' if self.lateral_on
                         else 'faults')
        if self.motion_on:
            names.append('horizontal motion')
        if self.salt_on:
            names.append('salt')
        if self.thermal_on:
            names.append('thermal subsidence')
        if self.flexure_on:
            names.append('flexure')
        return names

    def fold(self, s, horizons, log) -> bool:
        """Fold the buried layers (and the horizons) by the slip of the
        last interval"""
        fs = self.faults
        slip = fs.last_slip
        active = [i for i in range(len(slip))
                  if slip[i] != 0 and fs.depth_dependent(i)]
        if not active:
            return True
        nx, ny = s.top.shape
        p = Packed(s.columns)
        # Deepest depth asked for: the columns and the horizons
        thick = np.zeros(p.sed.shape[0])
        for c in range(p.sed.shape[0]):
            lay = p.sed[c, 1:p.nlay[c]].sum(axis=1, dtype=np.float64)
            thick[c] = lay[lay > 0].sum()
        maxdepth = float(thick.max()) if thick.size else 0.0
        for k in range(len(horizons.surfaces)):
            d = s.top.astype(np.float64) - \
                horizons.surfaces[k].astype(np.float64) + \
                horizons.shifts[k].astype(np.float64)
            maxdepth = max(maxdepth, float(d.max()))
        levels = []
        for i in active:
            lv = fs.depth_levels(i, maxdepth * 1.0001 + fs.depth_step)
            if lv is None:
                print('\nERROR: the displacement at depth of a fault could '
                      'not be computed', file=log)
                return False
            levels.append(lv)
        nlev = min(len(lv) for lv in levels)
        lv = np.stack([np.stack(x[:nlev]) for x in levels]).astype(REAL)
        slips = np.array([slip[i] for i in active], REAL)
        step = float(fs.depth_step)
        fold_columns(p.sed, p.nlay, p.nsed, nx, ny, lv, slips, step)
        p.unpack()
        for k in range(len(horizons.surfaces)):
            fold_horizon(s.top, horizons.surfaces[k], horizons.shifts[k],
                         horizons.cut[k], lv, slips, step)
        return True

    def run(self, t, s, log, move, horizons=None) -> bool:
        """Move the structure over the (sub-)step t: the surface s.top is
        left without the tectonics. move(src, told) moves the columns;
        folding of buried layers lowers the horizons"""
        cfg = self.cfg
        out = s.output
        if not s.tectonics.size:  # first step: written as initial state
            s.tectonics = np.zeros(s.top.shape, REAL)
            gw.write_grid(out, 'TECTONICS', s.tectonics)
            if self.faults_on:
                gw.write_grid(out, 'FAULT_THROW', s.tectonics)
            if self.stack_:
                gw.write_grid(out, 'FAULT_BURIED', s.tectonics)
            if self.flex_before.size:
                gw.write_grid(out, 'FLEX_DEFLECTION', self.flex_before)
            if self.thermal_before.size:
                gw.write_grid(out, 'THERMAL_SUBS', self.thermal_before)
            if self.salt_on:
                gw.write_grid(out, 'SALT_THICKNESS', self.salt.thickness())
                gw.write_grid(out, 'SALT_ROOF', self.salt_roof)
        surface = None  # surface at the start (thrust sequence by taper)
        if self.faults_on and self.faults.sequence_by_taper():
            surface = s.top.copy()
        s.top -= s.tectonics
        told = s.tectonics.copy() if self.lateral_on or self.motion_on \
            else _empty()
        update_tectonics(s.tectonics, t.begin, t.end, cfg.tectonics)
        if self.faults_on:
            ok, thr = self.faults.add_displacement(s.tectonics, t.begin,
                                                   t.end, log, surface)
            if not ok:
                print(f'\nERROR: faults failed in step {t.step + 1}',
                      file=log)
                return False
            self.step_throw = thr if not self.step_throw.size else \
                self.step_throw + thr
            if self.fold_ and not self.fold(s, horizons, log):
                return False
            if self.lateral_on:
                moved, src = self.faults.lateral_sources()
                if self.stack_:
                    # Footwall columns covered by the hanging wall: their
                    # sediment is buried under the node
                    if not self.buried.size:
                        self.buried = np.zeros(s.top.shape, REAL)
                    under = self.faults.buried()
                    bf = self.buried.ravel(order='F').copy()
                    for q in np.nonzero(under >= 0)[0]:
                        col = s.columns.cols[q]
                        h = 0.0
                        for layer in range(1, len(col.layers)):
                            h += float(col.thick_at(layer))
                        u = under[q]
                        bf[u] = REAL(float(bf[u]) + h)
                    self.buried[...] = bf.reshape(self.buried.shape,
                                                  order='F')
                move(src if moved else np.zeros(0, np.int64), told)
        if self.motion_on:
            # The columns keep their thickness: the tectonic and flexural
            # displacement stays with the grid (the plate under them)
            moved, src = self.motion.sources(t.begin, t.end)
            move(src if moved else np.zeros(0, np.int64),
                 np.zeros(s.top.shape, REAL))
        if self.salt_on:  # the salt flows: the surface moves with it
            sea = REAL(interpolate_value(cfg.time.sealevel_curve, t.end))
            deposit = s.top - self.salt_top0
            dz = self.salt.step(deposit, s.top + s.tectonics, sea,
                                t.duration, log, s.stability)
            if dz is None:
                print(f'\nERROR: salt failed in step {t.step + 1}', file=log)
                return False
            s.tectonics += dz
            self.salt_roof = self.salt.overburden(deposit)
        if self.thermal_on:
            dz = self.thermal.step(t.begin, t.end)
            s.tectonics -= dz
            self.thermal_subs += dz
        if self.flexure_on and self.general:
            self.flex_general(s, t)
        elif self.flexure_on:
            fl = self.flexure
            sea = REAL(interpolate_value(cfg.time.sealevel_curve, t.end))
            depth = np.clip(sea - (s.top + s.tectonics), REAL(0),
                            np.finfo(REAL).max).astype(REAL)
            if cfg.flexure.tect_density > 0:
                dt = s.tectonics + self.flex - self.flex_tect0
                if self.thermal_on:
                    dt += self.thermal_subs
                w = fl.solve(fl.load(s.top - self.flex_top0,
                                     depth - self.flex_water0, dt))
            else:
                w = fl.solve(fl.load(s.top - self.flex_top0,
                                     depth - self.flex_water0))
            s.tectonics -= w - self.flex
            self.flex = w
        return True

    def flex_general(self, s, t):
        """General plate: updated every update_interval ka; with a Te
        that grows with the plate age each load change is carried by the
        plate of its time"""
        cfg = self.cfg
        fl = self.flexure
        f = cfg.flexure
        every = float(f.update_interval)
        end = float(t.end)
        if self.flex_time is not None and every > 0 and \
                end - self.flex_time < every * (1 - 1e-9):
            return
        self.flex_time = end
        sea = REAL(interpolate_value(cfg.time.sealevel_curve, t.end))
        depth = np.clip(sea - (s.top + s.tectonics), REAL(0),
                        np.finfo(REAL).max).astype(REAL)
        dt = None
        if f.tect_density > 0:
            dt = s.tectonics + self.flex - self.flex_tect0
            if self.thermal_on:
                dt += self.thermal_subs
        load = Flexure.load(fl, s.top - self.flex_top0,
                            depth - self.flex_water0, dt)
        if fl.aging:
            fl.factorise(end)
            q = load.astype(np.float64)
            dw = fl.solve((q - self.flex_q).astype(REAL))
            self.flex_q = q
            w = (self.flex.astype(np.float64) +
                 dw.astype(np.float64)).astype(REAL)
        else:
            w = fl.solve(load)
        s.tectonics -= w - self.flex
        self.flex = w

    def write_maps(self, out):
        if self.faults_on:
            gw.write_grid(out, 'FAULT_THROW', self.step_throw)
        if self.stack_:
            gw.write_grid(out, 'FAULT_BURIED', self.buried if
                          self.buried.size else
                          np.zeros(self.step_throw.shape, REAL))
        if self.flex_before.size:
            gw.write_grid(out, 'FLEX_DEFLECTION',
                          self.flex_before + self.flex if self.flexure_on
                          else self.flex_before)
        if self.thermal_before.size:
            gw.write_grid(out, 'THERMAL_SUBS',
                          self.thermal_before + self.thermal_subs
                          if self.thermal_on else self.thermal_before)
        if self.salt_on:
            gw.write_grid(out, 'SALT_THICKNESS', self.salt.thickness())
            gw.write_grid(out, 'SALT_ROOF', self.salt_roof)
