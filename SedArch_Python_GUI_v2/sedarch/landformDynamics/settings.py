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
"""Settings of landformDynamics and their reading from the run file.

[landformDynamics]
  edge = "extrapolate" | "closed" | "fixed"
  rain = 1                      # m/a, on the land
  substeps = 1                  # time steps per SedArch (sub-)step
  routing_depth_limit = 0       # m below sea level where the offshore
                                # sediment stops (0: no limit)
  fill_initial_depressions = false
  rain_per_km = 0               # m/a more rain per km of height above
                                # sea level (0: none; negative: less)
  rain_exponent = 0             # erodibility x (rain in m/a)^rain_exponent
                                # (0: rain only through the discharge)
[[landformDynamics.rain_period]]  # rain periods (the last one that holds
  start = 0                     # the time wins; outside them: rain)
  end = 1000                    # ka
  rate = 2                      # m/a, or
  map = "rain.grid"             # m/a, a map (not with rate)
[landformDynamics.orographic]     # Smith and Barstad (2004) rain; defaults:
  wind_speed = 15               # m/s       their worked example
  wind_azimuth = 225            # degrees clockwise from north, wind from
  buoyancy_frequency = 0.005    # 1/s, moist
  moisture_scale_height = 2500  # m
  condensation_time = 1000      # s
  fallout_time = 1000           # s
  uplift_sensitivity = 0.0083   # kg/m3 (Cw)
  wet_share = 1                 # share of the time this wind blows
[landformDynamics.rivers]
  erodibility = 0               # K, rate per a with (P A) in m3/a
  area_exponent = 0.5
  slope_exponent = 1
  deposit = true
  floodplain_slope = 0          # m/m
  floodplain_share = 0          # 0 to 1
  lake_fill_limit = 0           # m per step (0: no limit)
  law = "detachment"            # or "capacity", "linear_decline",
                                # "parabolic", "abrasion", "cover",
                                # "saltation" (laws.py)
  capacity_coefficient = 0      # Kc: Qc = Kc (P A)^a S^b, m3/a
  capacity_area_exponent = 1.5  # a
  capacity_slope_exponent = 1   # b
  width_coefficient = 0         # Kw: W = Kw (P A)^c, m
  width_exponent = 0.5          # c
  sediment_erodibility = 1      # x erodibility on deposits (the rock:
                                # its [[bedrock_unit]] factor)
  active_layer = 0              # m: the two factors blend over thinner
                                # deposits ("detachment"; 0: any deposit
                                # covers the rock)
[landformDynamics.offshore]
  passes = 0
  pass_share = 0.5              # 0 to 1: share passed on at each pass
  spreading_diffusivity = 0     # m2/ka
  plunging_concentration = 0    # kg/m3: a river load this dense plunges
                                # (hyperpycnal flow); 0: none
  load_density = 1600           # kg of dry load in 1 m3 of deposit
  bypass_slope = 0              # m/m: the plunged load runs on while the
                                # sea floor is steeper (0: to the floor)
[landformDynamics.creep]
  land_diffusivity = 0          # m2/ka
  seafloor_diffusivity = 0      # m2/ka
  limit_slope = 0               # m/m: Sc of non-linear creep; 0: linear
"""

from __future__ import annotations

from dataclasses import dataclass, field

from .laws import CAPACITY, DETACHMENT, LAW_NAMES, LAWS, WIDTH_LAWS


EDGES = {'extrapolate': 0, 'closed': 1, 'fixed': 2}
EDGE_NAMES = {v: k for k, v in EDGES.items()}


@dataclass
class RiverSettings:
    erodibility: float = 0.0
    area_exponent: float = 0.5
    slope_exponent: float = 1.0
    deposit: bool = True
    floodplain_slope: float = 0.0
    floodplain_share: float = 0.0
    lake_fill_limit: float = 0.0
    law: int = DETACHMENT
    # Gasparini et al. (2007): mt = 1.5, nt = 1 (also Whipple and Tucker
    # 2002, nt = 1); channel width exponent b = 1/2
    capacity_coefficient: float = 0.0
    capacity_area_exponent: float = 1.5
    capacity_slope_exponent: float = 1.0
    width_coefficient: float = 0.0
    width_exponent: float = 0.5
    sediment_erodibility: float = 1.0
    active_layer: float = 0.0


@dataclass
class OffshoreSettings:
    passes: int = 0
    pass_share: float = 0.5
    spreading_diffusivity: float = 0.0
    plunging_concentration: float = 0.0  # kg/m3; 0: no hyperpycnal flows
    load_density: float = 1600.0  # kg/m3, dry
    bypass_slope: float = 0.0


@dataclass
class CreepSettings:
    land_diffusivity: float = 0.0
    seafloor_diffusivity: float = 0.0
    limit_slope: float = 0.0  # Sc (Roering et al. 1999); 0: linear


@dataclass
class RainPeriod:
    start: float = 0.0  # ka
    end: float = 0.0  # ka
    rate: float = 0.0  # m/a (with no map)
    map: object = None  # (nx, ny) m/a, or None


@dataclass
class OrographicSettings:
    # Defaults: the worked example of Smith and Barstad (2004), section 5b
    # and 7 (Cw = 7.4 g/m3 x 6.5 / 5.8, their eq. A9)
    wind_speed: float = 15.0  # m/s
    wind_azimuth: float = 225.0  # degrees, wind from
    buoyancy_frequency: float = 0.005  # 1/s
    moisture_scale_height: float = 2500.0  # m
    condensation_time: float = 1000.0  # s
    fallout_time: float = 1000.0  # s
    uplift_sensitivity: float = 7.4e-3 * 6.5 / 5.8  # kg/m3
    wet_share: float = 1.0


@dataclass
class LandformSettings:
    on: bool = False
    edge: int = 0
    rain: float = 1.0
    substeps: int = 1
    routing_depth_limit: float = 0.0
    fill_initial_depressions: bool = False
    rain_per_km: float = 0.0
    rain_exponent: float = 0.0
    rain_periods: list = field(default_factory=list)
    orographic: object = None  # OrographicSettings, or None
    rivers: RiverSettings = field(default_factory=RiverSettings)
    offshore: OffshoreSettings = field(default_factory=OffshoreSettings)
    creep: CreepSettings = field(default_factory=CreepSettings)


_TOP = {'edge', 'rain', 'substeps', 'routing_depth_limit',
        'fill_initial_depressions', 'rain_per_km', 'rain_exponent',
        'rain_period', 'orographic', 'rivers', 'offshore', 'creep'}
_RAIN = {'start', 'end', 'rate', 'map'}
_OROGRAPHIC = ('wind_speed', 'wind_azimuth', 'buoyancy_frequency',
               'moisture_scale_height', 'condensation_time', 'fallout_time',
               'uplift_sensitivity', 'wet_share')
_RIVERS = ('erodibility', 'area_exponent', 'slope_exponent',
           'floodplain_slope', 'floodplain_share', 'lake_fill_limit',
           'capacity_coefficient', 'capacity_area_exponent',
           'capacity_slope_exponent', 'width_coefficient', 'width_exponent',
           'sediment_erodibility', 'active_layer')
_OFFSHORE = ('passes', 'pass_share', 'spreading_diffusivity',
             'plunging_concentration', 'load_density', 'bypass_slope')
_CREEP = ('land_diffusivity', 'seafloor_diffusivity', 'limit_slope')


def read_landform(r, root, cfg):
    """Read [landformDynamics] (r: config._Reader) into cfg.landform"""
    v = root.find('landformDynamics')
    if v is None:
        return
    s = cfg.landform
    s.on = True
    t = r.single(v, 'landformDynamics', _TOP)
    if t.find('edge') is not None:
        s.edge = r.choice(t.find('edge'), 'edge', EDGES)
        if s.edge not in EDGE_NAMES:
            r.fail(t.find('edge'), 'edge must be one of: ' + ', '.join(EDGES))
    for k in ('rain', 'routing_depth_limit', 'rain_per_km',
              'rain_exponent'):
        if t.find(k) is not None:
            setattr(s, k, float(r.number(t.find(k), k)))
    if t.find('substeps') is not None:
        s.substeps = int(r.number(t.find('substeps'), 'substeps'))
    if t.find('fill_initial_depressions') is not None:
        s.fill_initial_depressions = r.flag(
            t.find('fill_initial_depressions'), 'fill_initial_depressions')
    _read_rain_periods(r, t, s)
    if t.find('orographic') is not None:
        ot = r.single(t.find('orographic'), 'landformDynamics.orographic',
                      set(_OROGRAPHIC))
        s.orographic = OrographicSettings()
        for k in _OROGRAPHIC:
            if ot.find(k) is not None:
                setattr(s.orographic, k, float(r.number(ot.find(k), k)))
    for name, keys, obj in (('rivers', _RIVERS, s.rivers),
                            ('offshore', _OFFSHORE, s.offshore),
                            ('creep', _CREEP, s.creep)):
        sub = t.find(name)
        if sub is None:
            continue
        known = set(keys) | ({'deposit', 'law'} if name == 'rivers'
                             else set())
        st = r.single(sub, f'landformDynamics.{name}', known)
        for k in keys:
            if st.find(k) is not None:
                x = float(r.number(st.find(k), k))
                setattr(obj, k, int(x) if k == 'passes' else x)
        if name == 'rivers' and st.find('deposit') is not None:
            obj.deposit = r.flag(st.find('deposit'), 'deposit')
        if name == 'rivers' and st.find('law') is not None:
            obj.law = r.choice(st.find('law'), 'law', LAWS)
            if obj.law not in LAW_NAMES:
                r.fail(st.find('law'), 'law must be one of: ' +
                       ', '.join(LAWS))
    _check(r, t, s)


def _read_rain_periods(r, t, s):
    """[[landformDynamics.rain_period]]: rain periods"""
    v = t.find('rain_period')
    if v is None:
        return
    if v.is_table():
        items = [v]
    elif v.is_array() and v.table_array:
        items = list(v.items)
    else:
        r.fail(v, 'rain_period must be tables '
               '[[landformDynamics.rain_period]]')
    for i, it in enumerate(items):
        name = f'landformDynamics.rain_period {i + 1}'
        pt = r.table(it, name, _RAIN)
        p = RainPeriod()
        for k in ('start', 'end'):
            if pt.find(k) is None:
                r.fail(pt, f'{name}: {k} is required')
            setattr(p, k, float(r.number(pt.find(k), k)))
        if (pt.find('rate') is None) == (pt.find('map') is None):
            r.fail(pt, f'{name}: give one of rate, map')
        if pt.find('rate') is not None:
            p.rate = float(r.number(pt.find('rate'), 'rate'))
            if p.rate < 0:
                r.fail(pt.find('rate'), f'{name}: rate must be 0 or more')
        else:
            p.map = r.map(pt.find('map'), f'{name} map')
            if float(p.map.min()) < 0:
                r.fail(pt.find('map'), f'{name}: the map must be 0 or '
                       'more')
        if p.end <= p.start:
            r.fail(pt, f'{name}: end must be after start')
        s.rain_periods.append(p)


def _check(r, t, s):
    rv, of, cr = s.rivers, s.offshore, s.creep
    bad = []
    if s.rain <= 0:
        bad.append('rain must be above 0')
    if s.rain_exponent < 0:
        bad.append('rain_exponent must be 0 or more')
    o = s.orographic
    if o is not None:
        if o.wind_speed <= 0 or o.buoyancy_frequency < 0 or \
                o.moisture_scale_height < 0 or o.condensation_time < 0 or \
                o.fallout_time < 0 or o.uplift_sensitivity < 0:
            bad.append('orographic: wind_speed must be above 0, '
                       'buoyancy_frequency, moisture_scale_height, '
                       'condensation_time, fallout_time and '
                       'uplift_sensitivity 0 or more')
        if not 0 <= o.wet_share <= 1:
            bad.append('orographic: wet_share must be 0 to 1')
        if s.rain_per_km != 0:
            bad.append('orographic and rain_per_km cannot be used together')
    if s.substeps < 1:
        bad.append('substeps must be 1 or more')
    if s.routing_depth_limit < 0:
        bad.append('routing_depth_limit must be 0 or more')
    if rv.erodibility < 0 or rv.area_exponent < 0 or rv.slope_exponent < 0 \
            or (rv.law == DETACHMENT and rv.slope_exponent == 0):
        bad.append('rivers: erodibility, area_exponent and slope_exponent '
                   'must be 0 or more (slope_exponent above 0 for law '
                   '"detachment")')
    if rv.law != DETACHMENT:
        if rv.capacity_coefficient <= 0 or rv.capacity_area_exponent < 0 \
                or rv.capacity_slope_exponent <= 0:
            bad.append(f'rivers: law "{LAW_NAMES[rv.law]}" needs '
                       'capacity_coefficient above 0; '
                       'capacity_area_exponent must be 0 or more, '
                       'capacity_slope_exponent above 0')
        if rv.law != CAPACITY and rv.erodibility <= 0:
            bad.append(f'rivers: law "{LAW_NAMES[rv.law]}" needs '
                       'erodibility above 0')
        if rv.law in WIDTH_LAWS and rv.width_coefficient <= 0:
            bad.append(f'rivers: law "{LAW_NAMES[rv.law]}" needs '
                       'width_coefficient above 0')
    if rv.width_coefficient < 0 or rv.sediment_erodibility < 0 or \
            rv.active_layer < 0:
        bad.append('rivers: width_coefficient, sediment_erodibility and '
                   'active_layer must be 0 or more')
    if rv.floodplain_slope < 0 or not 0 <= rv.floodplain_share <= 1 or \
            rv.lake_fill_limit < 0:
        bad.append('rivers: floodplain_slope and lake_fill_limit must be 0 '
                   'or more, floodplain_share 0 to 1')
    if of.passes < 0 or not 0 <= of.pass_share <= 1 or \
            of.spreading_diffusivity < 0:
        bad.append('offshore: passes and spreading_diffusivity must be 0 '
                   'or more, pass_share 0 to 1')
    if of.plunging_concentration < 0 or of.load_density <= 0 or \
            of.bypass_slope < 0:
        bad.append('offshore: plunging_concentration and bypass_slope '
                   'must be 0 or more, load_density above 0')
    if cr.land_diffusivity < 0 or cr.seafloor_diffusivity < 0 or \
            cr.limit_slope < 0:
        bad.append('creep: diffusivities and limit_slope must be 0 or '
                   'more')
    if bad:
        r.fail(t, '[landformDynamics]: ' + '; '.join(bad))
