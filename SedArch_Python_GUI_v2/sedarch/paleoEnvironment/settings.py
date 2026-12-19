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
"""Settings of paleoEnvironment and their reading from the run file.

[paleoEnvironment]
  combine = "minimum"           # or "product": how the factors of the
                                # environment make the suitability
  lime_mud_sediment = 0         # sediment class of the lime mud (0: none)
[[paleoEnvironment.producer]]   # one per producer community
  name = "corals"               # letters, digits and _ (map names)
  sediment = 2                  # sediment class it lays down
  growth_rate = 10              # 1/ka at full suitability
  crowding = 10                 # 1/ka, the quadratic (crowding) loss
  carrying_capacity = "suitability"  # the population levels out at
                                # growth_rate x suitability / crowding;
                                # "full": at 1 wherever it can grow (the
                                # crowding is then the growth rate)
  death_rate = 0                # 1/ka, linear losses
  production = 5                # m/ka at a population of 1
  mud_production = 0            # m/ka of lime mud at a population of 1
  mud_harm = 0                  # 1/m: loss rate per m/ka of lime mud made
  clastic_harm = 0              # 1/m: loss rate per m/ka of clastic input
  critical_clastic_rate = 0     # m/ka: above it the population falls to
                                # its seed (0: never)
  seed = 0.001                  # population after a die-out
  initial = 0.001               # population at the start (default: seed)
  depth = [0, 0, 0, 25]         # m below sea level: trapezoid A B C D
                                # (0 below A and above D, 1 from B to C)
  slope = [0, 0, 0.05, 0.2]     # m/m (optional)
  wave_energy = [...]           # of [[wave]] (optional)
  clastic_rate = [...]          # m/ka of clastic input (optional)
  light = [...]                 # share of the surface light at the bed
  temperature = [...]           # degrees C
  salinity = [...]              # of the water (as open_sea)
  nutrients = [...]             # of the water (as open_sea)
  suspended = [...]             # kg/m3 of suspended sediment
  flow_speed = [...]            # m/s
  oxygen = [...]                # 0 to 1 (of [organic], the step before)
  suspended_harm = 0            # 1/ka per kg/m3 of suspended sediment: one
                                #   number for all, or one per sediment
  builds_reef = false           # its sediment builds reefs (classes)
[[paleoEnvironment.interaction]]
  producer = "corals"           # the producer affected
  by = "rudists"                # the producer that affects it
  rate = -100                   # 1/ka per unit population of `by`
                                # (+ helps, - harms)
[paleoEnvironment.water]        # steady depth-averaged flow of each step
  open_edges = ["east"]         # edges open to the sea: west (x = 0),
                                # east, south (y = 0), north
  mixing = 10                   # m2/a at the sea surface
  mixing_decay = 0.1            # 1/m: mixing x exp(-mixing_decay depth)
  dispersivity = 950            # m (x the flow speed)
  evaporation = 0               # m/a of water lost at the surface
  min_depth = 1                 # m: shallower water takes no part in
                                #   the flow
  far_field_speed = 0           # m/s of a far-field current through the
  far_field_azimuth = 0         #   open edges, to this azimuth (degrees,
                                #   0 = +y, 90 = +x): the open-edge nodes
                                #   hold the potential of the uniform
                                #   current (0: no far-field current)
[[paleoEnvironment.inflow]]     # rivers and other inflows
  x = 0                         # m from the grid origin
  y = 5000
  discharge = 3.5               # m3/s
  sediment_supply = [...]       # kg/s of each sediment
  salinity = 0                  # of the inflowing water
  nutrients = 0
[paleoEnvironment.suspension]   # sediment carried in suspension
  settling_velocity = [...]     # m/day of each sediment (0: not carried)
  critical_velocity = [...]     # m/day: no settling at this flow speed
  dry_density = 1600            # kg/m3 of the deposit
  carry_lime_mud = false        # lime mud goes into suspension
[paleoEnvironment.light]
  water_attenuation = 0.05      # 1/m of clear water
  sediment_attenuation = 0.1    # 1/m per kg/m3 of suspended sediment
[paleoEnvironment.temperature]
  profile = [[0, 28], [100, 18]]  # [m below sea level, degrees C]
  time_curve = [[0, 0]]         # [ka, degrees C added] (optional)
[paleoEnvironment.salinity]
  open_sea = 35                 # at the open edges
[paleoEnvironment.nutrients]
  open_sea = 1                  # at the open edges (any unit)
  uptake_rate = 0               # 1/a
[[paleoEnvironment.wind]]       # one per wind (aeolian transport)
  speed = 15                    # m/s at wind_height
  blows_from = 270              # degrees clockwise from north (+y)
  time_share = 0.07             # share of the time it blows
  speed_curve = [[0, 1]]        # [ka, factor] (optional)
[paleoEnvironment.aeolian]      # optional: how the wind moves sediment
  flux_law = "duran"            # or "kawamura"
  flux_coefficient = 5          # default 5 (duran), 2.78 (kawamura)
  wind_height = 10              # m above the ground of the wind speeds
  air_density = 1.2             # kg/m3
  air_viscosity = 1.8e-5        # kg/m/s
  grain_density = 2650          # kg/m3
  cohesion = 2.9e-4             # N/m (1.65e-4 to 5e-4)
  impact_ratio = 0.8            # impact / fluid threshold
  roughness_factor = 1          # k_s = factor x mean grain diameter
  soil_moisture = 0             # gravimetric %
  clay_content = 0              # %
  roughness_density = 0         # lambda of plants, pebbles (0: none)
  basal_frontal_ratio = 1       # sigma (no default: needed with
                                #   roughness_density)
  drag_ratio = 100              # beta
  peak_shear_factor = 0.5       # m
  dry_density = 1600            # kg/m3 of the deposit
  water_table_height = 0        # m above sea level: no deflation below
  erodible_depth = 0            # m below the surface the wind reaches in
                                #   a step (0: no limit)
  loose_basement = false        # the basement is loose sediment
  critical_fetch = 0            # m: downwind of water the flux rises as
                                #   sin(pi/2 F/Fc) to saturation at Fc
                                #   (Bauer and Davidson-Arnott 2003; tens
                                #   to over 100 m on moist beaches,
                                #   Delgado-Fernandez 2010); 0: saturated
                                #   within a cell
  dust_diameter = 0.0625        # mm: finer grains are dust
  dust_efficiency = 0           # 1/m: dust flux / sand flux (0: no dust)
  turbulent_exchange = 0        # m2/s: dust travel U 2 eps / w^2
  dunes = "flux"                # or "slabs" (grids of metres)
  slab_aspect = 0.333           # slab height / cell side
  slab_jump = 5                 # cells per hop
  deposit_on_sand = 0.6         # probability a slab is laid on sand
  deposit_on_bare = 0.4         # ... on bare ground
  shadow_angle = 15             # degrees: the lee shadow
  angle_of_repose = 30          # degrees
  shadow_shelter = false        # no slab is lifted in a shadow
  slab_edges = "periodic"       # or "open"
  random_seed = 1
[paleoEnvironment.classes]      # ENV_CLASS: the environment of each step
  wave_setting = "epeiric_basin"  # effective wave bases of a setting
                                #   (Immenhauser 2009, Table 1):
                                #   ocean_margin 30 / 150 m, epeiric_basin
                                #   8 / 30, shallow_clastic_sea 6 / 15,
                                #   protected_coast 1 / (give the storm one)
  fair_weather_wave_period = 6  # s: base = one third of the deep-water
  storm_wave_period = 10        #   wavelength g T^2 / (2 pi) (Immenhauser
                                #   2009)
  fair_weather_wave_base = 10   # m below sea level (given depths come first,
  storm_wave_base = 40          #   then periods, then the setting)
  slope_angle = 1               # degrees: steeper sea floor is slope
  open_edges = ["east"]         # edges where the open sea is (default
                                #   all four; [] none: all water is lake)
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

from .producers import COMBINES, FACTOR_KEYS

CAPACITIES = ('suitability', 'full')
_KEYS = ('combine', 'lime_mud_sediment', 'producer', 'interaction',
         'water', 'inflow', 'suspension', 'light', 'temperature',
         'salinity', 'nutrients', 'wind', 'aeolian', 'classes')
_PRODUCER_KEYS = ('name', 'sediment', 'growth_rate', 'crowding',
                  'carrying_capacity', 'death_rate', 'production',
                  'mud_production', 'mud_harm', 'clastic_harm',
                  'critical_clastic_rate', 'seed', 'initial',
                  'suspended_harm', 'builds_reef') + FACTOR_KEYS
_NUMBERS = ('growth_rate', 'crowding', 'death_rate', 'production',
            'mud_production', 'mud_harm', 'clastic_harm',
            'critical_clastic_rate', 'seed')
_INTERACTION_KEYS = ('producer', 'by', 'rate')


@dataclass
class Producer:
    name: str = ''
    sediment: int = 0
    growth_rate: float = 0.0
    crowding: float = 0.0
    carrying_capacity: str = 'suitability'
    death_rate: float = 0.0
    production: float = 0.0
    mud_production: float = 0.0
    mud_harm: float = 0.0
    clastic_harm: float = 0.0
    critical_clastic_rate: float = 0.0
    seed: float = 0.001
    initial: float | None = None
    suspended_harm: tuple = ()     # per sediment, or one for all
    builds_reef: bool = False
    # trapezoids (A, B, C, D) by factor key; depth always given
    factors: dict = field(default_factory=dict)


@dataclass
class Water:
    open_edges: tuple = ()
    mixing: float = 0.0          # m2/a
    mixing_decay: float = 0.0    # 1/m
    dispersivity: float = 0.0    # m
    evaporation: float = 0.0     # m/a
    min_depth: float = 1.0       # m: shallower water takes no part in
    #                              the flow (Bitzer and Salas 2002, Table 1)
    far_field_speed: float = 0.0     # m/s
    far_field_azimuth: float = 0.0   # degrees (0 = +y, 90 = +x)


@dataclass
class Inflow:
    x: float = 0.0
    y: float = 0.0
    discharge: float = 0.0       # m3/s
    sediment_supply: tuple = ()  # kg/s per sediment
    salinity: float = 0.0
    nutrients: float = 0.0


@dataclass
class Suspension:
    settling_velocity: tuple = ()  # m/day per sediment
    critical_velocity: tuple = ()  # m/day per sediment
    dry_density: float = 0.0       # kg/m3
    carry_lime_mud: bool = False


@dataclass
class Light:
    water_attenuation: float = 0.0     # 1/m
    sediment_attenuation: float = 0.0  # m2/kg


@dataclass
class Temperature:
    depths: tuple = ()           # m
    values: tuple = ()           # degrees C
    time_curve: object = None    # complex curve (ka + i degrees C) or None


@dataclass
class Wind:
    speed: float = 0.0           # m/s at the wind height
    blows_from: float = 0.0      # degrees clockwise from north (+y)
    time_share: float = 1.0      # share of the time
    speed_curve: object = None   # complex curve (ka + i factor) or None


@dataclass
class Aeolian:
    # sources: Kok et al. (2012), Table 2.3 (air, grains, impact ratio),
    # eq. 2.8 (cohesion 1.65e-4 to 5e-4 N/m, 2.9e-4 of Kok and Renno 2006),
    # eq. 4.6 (beta about 100, m about 0.5 of Raupach et al. 1993), and the
    # 62.5 micron limit of dust; Werner (1995) for the slabs
    flux_law: str = 'duran'
    flux_coefficient: float | None = None
    wind_height: float = 10.0
    air_density: float = 1.2
    air_viscosity: float = 1.8e-5
    grain_density: float = 2650.0
    cohesion: float = 2.9e-4
    impact_ratio: float = 0.8
    roughness_factor: float = 1.0
    soil_moisture: float = 0.0
    clay_content: float = 0.0
    roughness_density: float = 0.0
    basal_frontal_ratio: float = 0.0
    drag_ratio: float = 100.0
    peak_shear_factor: float = 0.5
    dry_density: float = 1600.0
    water_table_height: float = 0.0
    erodible_depth: float = 0.0
    loose_basement: bool = False
    critical_fetch: float = 0.0
    dust_diameter: float = 0.0625
    dust_efficiency: float = 0.0
    turbulent_exchange: float = 0.0
    dunes: str = 'flux'
    slab_aspect: float = 1.0 / 3.0
    slab_jump: int = 5
    deposit_on_sand: float = 0.6
    deposit_on_bare: float = 0.4
    shadow_angle: float = 15.0
    angle_of_repose: float = 30.0
    shadow_shelter: bool = False
    slab_edges: str = 'periodic'
    random_seed: int = 1


@dataclass
class Classes:
    fair_weather_wave_base: float = 0.0   # m below sea level
    storm_wave_base: float = 0.0          # m below sea level
    slope_angle: float = 1.0              # degrees
    wave_setting: str = ''
    open_edges: tuple = ('west', 'east', 'south', 'north')


@dataclass
class EnvironmentSettings:
    on: bool = False
    combine: str = 'minimum'
    lime_mud_sediment: int = 0
    producers: list = field(default_factory=list)
    # (affected index, by index, rate 1/ka)
    interactions: list = field(default_factory=list)
    water: Water | None = None
    inflows: list = field(default_factory=list)
    suspension: Suspension | None = None
    light: Light | None = None
    temperature: Temperature | None = None
    salinity: float | None = None          # open sea
    nutrients: float | None = None         # open sea
    uptake_rate: float = 0.0               # 1/a
    winds: list = field(default_factory=list)
    aeolian: Aeolian = field(default_factory=Aeolian)
    classes: Classes | None = None

    @property
    def fields_on(self):
        return self.water is not None


def _trapezoid(r, v, what):
    x = [float(a) for a in r.vector(v, what)]
    if len(x) != 4 or not x[0] <= x[1] <= x[2] <= x[3]:
        r.fail(v, f'{what} must be four numbers A <= B <= C <= D')
    return tuple(x)


def read_environment(r, root, cfg):
    """Read [paleoEnvironment] (r: config._Reader) into cfg.environment"""
    v = root.find('paleoEnvironment')
    if v is None:
        return
    s = cfg.environment
    s.on = True
    t = r.single(v, 'paleoEnvironment', _KEYS)
    if t.find('combine') is not None:
        name = r.string(t.find('combine'), 'combine').lower()
        if name not in COMBINES:
            r.fail(t.find('combine'), 'combine must be one of: ' +
                   ', '.join(COMBINES))
        s.combine = name
    if t.find('lime_mud_sediment') is not None:
        s.lime_mud_sediment = int(r.number(t.find('lime_mud_sediment'),
                                           'lime_mud_sediment'))
    pv = t.find('producer')
    items = [] if pv is None else (pv.items if pv.is_array() else [pv])
    for i, it in enumerate(items):
        name = f'paleoEnvironment.producer {i + 1}'
        pt = r.table(it, name, _PRODUCER_KEYS)
        p = Producer()
        bad = []
        if pt.find('name') is None or pt.find('sediment') is None or \
                pt.find('depth') is None:
            r.fail(it, f'[[{name}]]: give name, sediment and depth')
        p.name = r.string(pt.find('name'), 'name')
        if not re.fullmatch(r'[A-Za-z][A-Za-z0-9_]*', p.name):
            bad.append('name must be letters, digits and _, starting with a '
                       'letter')
        p.sediment = int(r.number(pt.find('sediment'), 'sediment'))
        for k in _NUMBERS:
            if pt.find(k) is not None:
                setattr(p, k, float(r.number(pt.find(k), k)))
        v = pt.find('suspended_harm')
        if v is not None:
            p.suspended_harm = tuple(float(a) for a in (
                r.vector(v, 'suspended_harm') if v.is_array()
                else [r.number(v, 'suspended_harm')]))
            if min(p.suspended_harm) < 0:
                bad.append('suspended_harm must be 0 or more')
        if pt.find('builds_reef') is not None:
            p.builds_reef = r.flag(pt.find('builds_reef'), 'builds_reef')
        if pt.find('initial') is not None:
            p.initial = float(r.number(pt.find('initial'), 'initial'))
        if pt.find('carrying_capacity') is not None:
            cap = r.string(pt.find('carrying_capacity'),
                           'carrying_capacity').lower()
            if cap not in CAPACITIES:
                bad.append('carrying_capacity must be one of: ' +
                           ', '.join(CAPACITIES))
            p.carrying_capacity = cap
        for k in FACTOR_KEYS:
            if pt.find(k) is not None:
                p.factors[k] = _trapezoid(r, pt.find(k), k)
        if any(getattr(p, k) < 0 for k in _NUMBERS):
            bad.append(', '.join(_NUMBERS) + ' must be 0 or more')
        if not 0 < p.seed <= 1:
            bad.append('seed must be above 0 and at most 1')
        if p.initial is not None and not 0 <= p.initial <= 1:
            bad.append('initial must be 0 to 1')
        if p.carrying_capacity == 'suitability' and p.growth_rate > 0 and \
                p.crowding <= 0:
            bad.append('crowding must be above 0 (or carrying_capacity = '
                       '"full")')
        if any(q.name == p.name for q in s.producers):
            bad.append(f'name "{p.name}" is used twice')
        if bad:
            r.fail(it, f'[[{name}]]: ' + '; '.join(bad))
        s.producers.append(p)
    _read_fields(r, t, s)
    _read_aeolian(r, t, s)
    _read_classes(r, t, s)
    if not s.producers and s.water is None and not s.winds and \
            s.classes is None:
        r.fail(v, '[paleoEnvironment]: give one or more '
               '[[paleoEnvironment.producer]], [paleoEnvironment.water], '
               '[[paleoEnvironment.wind]] or [paleoEnvironment.classes]')
    names = [p.name for p in s.producers]
    iv = t.find('interaction')
    items = [] if iv is None else (iv.items if iv.is_array() else [iv])
    for i, it in enumerate(items):
        name = f'paleoEnvironment.interaction {i + 1}'
        it_ = r.table(it, name, _INTERACTION_KEYS)
        if any(it_.find(k) is None for k in _INTERACTION_KEYS):
            r.fail(it, f'[[{name}]]: give producer, by and rate')
        a = r.string(it_.find('producer'), 'producer')
        b = r.string(it_.find('by'), 'by')
        if a not in names or b not in names or a == b:
            r.fail(it, f'[[{name}]]: producer and by must be two different '
                   'producer names')
        s.interactions.append((names.index(a), names.index(b),
                               float(r.number(it_.find('rate'), 'rate'))))
    if s.lime_mud_sediment == 0 and any(p.mud_production > 0
                                        for p in s.producers):
        r.fail(v, '[paleoEnvironment]: mud_production needs a '
               'lime_mud_sediment')


_WATER_KEYS = ('open_edges', 'mixing', 'mixing_decay', 'dispersivity',
               'evaporation', 'min_depth', 'far_field_speed',
               'far_field_azimuth')
_INFLOW_KEYS = ('x', 'y', 'discharge', 'sediment_supply', 'salinity',
                'nutrients')
_SUSPENSION_KEYS = ('settling_velocity', 'critical_velocity', 'dry_density',
                    'carry_lime_mud')
_EDGES = ('west', 'east', 'south', 'north')
# what each factor of a producer needs
NEEDS = {'light': 'light', 'temperature': 'temperature',
         'salinity': 'salinity', 'nutrients': 'nutrients',
         'suspended': 'suspension', 'flow_speed': 'water'}


def _nonneg(r, t, keys, obj, name):
    for k in keys:
        if t.find(k) is not None:
            x = float(r.number(t.find(k), k))
            if x < 0:
                r.fail(t.find(k), f'[{name}]: {k} must be 0 or more')
            setattr(obj, k, x)


def _read_fields(r, t, s):
    """Tables of the environment fields (water, inflows, suspension,
    light, temperature, salinity, nutrients)"""
    v = t.find('water')
    if v is not None:
        name = 'paleoEnvironment.water'
        wt = r.single(v, name, _WATER_KEYS)
        w = Water()
        e = wt.find('open_edges')
        if e is None or not e.is_array() or not e.items:
            r.fail(v, f'[{name}]: give open_edges, e.g. ["east"]')
        edges = []
        for it in e.items:
            x = r.string(it, 'open_edges').lower()
            if x not in _EDGES:
                r.fail(it, 'open_edges must name edges: ' + ', '.join(_EDGES))
            edges.append(x)
        w.open_edges = tuple(dict.fromkeys(edges))
        _nonneg(r, wt, _WATER_KEYS[1:-1], w, name)
        x = wt.find('far_field_azimuth')
        if x is not None:
            w.far_field_azimuth = float(r.number(x, 'far_field_azimuth'))
            if abs(w.far_field_azimuth) > 360:
                r.fail(x, 'far_field_azimuth must be at least -360 and at '
                       'most 360')
        s.water = w
    v = t.find('inflow')
    items = [] if v is None else (v.items if v.is_array() else [v])
    for i, it in enumerate(items):
        name = f'paleoEnvironment.inflow {i + 1}'
        ft = r.table(it, name, _INFLOW_KEYS)
        if any(ft.find(k) is None for k in ('x', 'y', 'discharge')):
            r.fail(it, f'[[{name}]]: give x, y and discharge')
        f = Inflow()
        f.x = float(r.number(ft.find('x'), 'x'))
        f.y = float(r.number(ft.find('y'), 'y'))
        _nonneg(r, ft, ('discharge', 'salinity', 'nutrients'), f, name)
        if f.discharge <= 0:
            r.fail(ft.find('discharge'), f'[[{name}]]: discharge must be '
                   'above 0')
        if ft.find('sediment_supply') is not None:
            sup = [float(a) for a in r.vector(ft.find('sediment_supply'),
                                              'sediment_supply')]
            if min(sup) < 0:
                r.fail(ft.find('sediment_supply'), f'[[{name}]]: '
                       'sediment_supply must be 0 or more')
            f.sediment_supply = tuple(sup)
        s.inflows.append(f)
    v = t.find('suspension')
    if v is not None:
        name = 'paleoEnvironment.suspension'
        st = r.single(v, name, _SUSPENSION_KEYS)
        q = Suspension()
        for k in ('settling_velocity', 'critical_velocity', 'dry_density'):
            if st.find(k) is None:
                r.fail(v, f'[{name}]: give settling_velocity, '
                       'critical_velocity and dry_density')
        for k in ('settling_velocity', 'critical_velocity'):
            x = [float(a) for a in r.vector(st.find(k), k)]
            if min(x) < 0:
                r.fail(st.find(k), f'[{name}]: {k} must be 0 or more')
            setattr(q, k, tuple(x))
        q.dry_density = float(r.number(st.find('dry_density'),
                                       'dry_density'))
        if q.dry_density <= 0:
            r.fail(st.find('dry_density'), f'[{name}]: dry_density must be '
                   'above 0')
        if len(q.settling_velocity) != len(q.critical_velocity):
            r.fail(v, f'[{name}]: settling_velocity and critical_velocity '
                   'must have the same length')
        if any(a > 0 and b <= 0 for a, b in zip(q.settling_velocity,
                                                 q.critical_velocity)):
            r.fail(v, f'[{name}]: critical_velocity must be above 0 where '
                   'the settling velocity is')
        if st.find('carry_lime_mud') is not None:
            q.carry_lime_mud = r.flag(st.find('carry_lime_mud'),
                                      'carry_lime_mud')
        s.suspension = q
    v = t.find('light')
    if v is not None:
        name = 'paleoEnvironment.light'
        lt = r.single(v, name, ('water_attenuation', 'sediment_attenuation'))
        if lt.find('water_attenuation') is None:
            r.fail(v, f'[{name}]: give water_attenuation')
        q = Light()
        _nonneg(r, lt, ('water_attenuation', 'sediment_attenuation'), q,
                name)
        s.light = q
    v = t.find('temperature')
    if v is not None:
        name = 'paleoEnvironment.temperature'
        tt = r.single(v, name, ('profile', 'time_curve'))
        if tt.find('profile') is None:
            r.fail(v, f'[{name}]: give profile = [[depth, degrees C], ...]')
        m = r.matrix(tt.find('profile'), 'profile', 2)
        if m.shape[0] != 2 or (len(m[0]) > 1 and
                               (m[0][1:] <= m[0][:-1]).any()):
            r.fail(tt.find('profile'), f'[{name}]: profile rows must be '
                   '[depth, degrees C] with depths rising')
        q = Temperature(tuple(float(a) for a in m[0]),
                        tuple(float(a) for a in m[1]))
        if tt.find('time_curve') is not None:
            q.time_curve = r.curve(tt.find('time_curve'), 'time_curve')
        s.temperature = q
    for key in ('salinity', 'nutrients'):
        v = t.find(key)
        if v is None:
            continue
        name = f'paleoEnvironment.{key}'
        keys = ('open_sea',) + (('uptake_rate',) if key == 'nutrients'
                                else ())
        kt = r.single(v, name, keys)
        if kt.find('open_sea') is None:
            r.fail(v, f'[{name}]: give open_sea')
        x = float(r.number(kt.find('open_sea'), 'open_sea'))
        if x < 0:
            r.fail(kt.find('open_sea'), f'[{name}]: open_sea must be 0 or '
                   'more')
        setattr(s, key, x)
        if kt.find('uptake_rate') is not None:
            s.uptake_rate = float(r.number(kt.find('uptake_rate'),
                                           'uptake_rate'))
            if s.uptake_rate < 0:
                r.fail(kt.find('uptake_rate'), f'[{name}]: uptake_rate must '
                       'be 0 or more')
    # what needs the water flow
    for k, what in (('inflow', s.inflows), ('suspension', s.suspension),
                    ('salinity', s.salinity), ('nutrients', s.nutrients)):
        if what not in (None, []) and s.water is None:
            r.fail(t.find(k), f'[paleoEnvironment.{k}] needs '
                   '[paleoEnvironment.water]')
    have = {'light': s.light, 'temperature': s.temperature,
            'salinity': s.salinity, 'nutrients': s.nutrients,
            'suspension': s.suspension, 'water': s.water}
    for p in s.producers:
        for k, need in NEEDS.items():
            if k in p.factors and have[need] is None:
                r.fail(t.find('producer'), f'producer {p.name}: {k} needs '
                       f'[paleoEnvironment.{need}]')
        if any(p.suspended_harm) and s.suspension is None:
            r.fail(t.find('producer'), f'producer {p.name}: suspended_harm '
                   'needs [paleoEnvironment.suspension]')
    if s.suspension is not None and s.suspension.carry_lime_mud and \
            not s.lime_mud_sediment:
        r.fail(t.find('suspension'), '[paleoEnvironment.suspension]: '
               'carry_lime_mud needs a lime_mud_sediment')


_WIND_KEYS = ('speed', 'blows_from', 'time_share', 'speed_curve')
_AEOLIAN_NUMBERS = ('flux_coefficient', 'wind_height', 'air_density',
                    'air_viscosity', 'grain_density', 'cohesion',
                    'impact_ratio', 'roughness_factor', 'soil_moisture',
                    'clay_content', 'roughness_density',
                    'basal_frontal_ratio', 'drag_ratio', 'peak_shear_factor',
                    'dry_density', 'water_table_height', 'erodible_depth',
                    'dust_diameter', 'dust_efficiency', 'turbulent_exchange',
                    'slab_aspect', 'slab_jump', 'deposit_on_sand',
                    'deposit_on_bare', 'shadow_angle', 'angle_of_repose',
                    'random_seed', 'critical_fetch')
_AEOLIAN_KEYS = _AEOLIAN_NUMBERS + ('flux_law', 'loose_basement', 'dunes',
                                    'shadow_shelter', 'slab_edges')
FLUX_LAWS = ('duran', 'kawamura')
DUNES = ('flux', 'slabs')
SLAB_EDGES = ('periodic', 'open')


def _read_aeolian(r, t, s):
    """[[paleoEnvironment.wind]] and [paleoEnvironment.aeolian]"""
    v = t.find('wind')
    items = [] if v is None else (v.items if v.is_array() else [v])
    for i, it in enumerate(items):
        name = f'paleoEnvironment.wind {i + 1}'
        wt = r.table(it, name, _WIND_KEYS)
        if wt.find('speed') is None or wt.find('blows_from') is None:
            r.fail(it, f'[[{name}]]: give speed and blows_from')
        w = Wind()
        w.speed = float(r.number(wt.find('speed'), 'speed'))
        w.blows_from = float(r.number(wt.find('blows_from'),
                                      'blows_from')) % 360.0
        if wt.find('time_share') is not None:
            w.time_share = float(r.number(wt.find('time_share'),
                                          'time_share'))
        if wt.find('speed_curve') is not None:
            w.speed_curve = r.curve(wt.find('speed_curve'), 'speed_curve')
        if w.speed < 0 or not 0 <= w.time_share <= 1:
            r.fail(it, f'[[{name}]]: speed must be 0 or more and time_share '
                   '0 to 1')
        s.winds.append(w)
    if len(s.winds) > 1 and sum(w.time_share for w in s.winds) > 1 + 1e-9:
        r.fail(v, '[[paleoEnvironment.wind]]: the time shares add up to '
               'more than 1')
    v = t.find('aeolian')
    if v is None:
        return
    name = 'paleoEnvironment.aeolian'
    if not s.winds:
        r.fail(v, f'[{name}] needs one or more [[paleoEnvironment.wind]]')
    at = r.single(v, name, _AEOLIAN_KEYS)
    a = s.aeolian
    for k in _AEOLIAN_NUMBERS:
        if at.find(k) is not None:
            x = float(r.number(at.find(k), k))
            if x < 0:
                r.fail(at.find(k), f'[{name}]: {k} must be 0 or more')
            setattr(a, k, int(x) if k in ('slab_jump', 'random_seed')
                    else x)
    for k, allowed in (('flux_law', FLUX_LAWS), ('dunes', DUNES),
                       ('slab_edges', SLAB_EDGES)):
        if at.find(k) is not None:
            x = r.string(at.find(k), k).lower()
            if x not in allowed:
                r.fail(at.find(k), f'[{name}]: {k} must be one of: ' +
                       ', '.join(allowed))
            setattr(a, k, x)
    for k in ('loose_basement', 'shadow_shelter'):
        if at.find(k) is not None:
            setattr(a, k, r.flag(at.find(k), k))
    bad = []
    for k in ('wind_height', 'air_density', 'grain_density', 'dry_density',
              'air_viscosity', 'impact_ratio', 'roughness_factor',
              'slab_aspect', 'slab_jump'):
        if getattr(a, k) <= 0:
            bad.append(f'{k} must be above 0')
    if a.flux_coefficient is not None and a.flux_coefficient <= 0:
        bad.append('flux_coefficient must be above 0')
    if a.impact_ratio > 1:
        bad.append('impact_ratio must be at most 1')
    if a.roughness_density > 0:
        if at.find('basal_frontal_ratio') is None:
            bad.append('roughness_density needs basal_frontal_ratio')
        elif a.peak_shear_factor * a.basal_frontal_ratio * \
                a.roughness_density >= 1:
            bad.append('peak_shear_factor x basal_frontal_ratio x '
                       'roughness_density must be below 1')
    if a.dust_efficiency > 0 and a.turbulent_exchange <= 0:
        bad.append('dust_efficiency needs turbulent_exchange')
    for k in ('deposit_on_sand', 'deposit_on_bare'):
        if getattr(a, k) > 1:
            bad.append(f'{k} must be 0 to 1')
    if a.dunes == 'slabs' and a.deposit_on_sand <= 0 and \
            a.deposit_on_bare <= 0:
        bad.append('deposit_on_sand or deposit_on_bare must be above 0')
    if not 0 < a.shadow_angle < 90 or not 0 < a.angle_of_repose < 90:
        bad.append('shadow_angle and angle_of_repose must be between 0 and '
                   '90 degrees')
    if a.dunes == 'slabs' and a.dust_efficiency > 0:
        bad.append('dust goes with dunes = "flux" only')
    if bad:
        r.fail(v, f'[{name}]: ' + '; '.join(bad))


_CLASSES_KEYS = ('fair_weather_wave_base', 'storm_wave_base', 'slope_angle',
                 'fair_weather_wave_period', 'storm_wave_period',
                 'open_edges', 'wave_setting')
# effective fair-weather and storm wave bases (m) of Immenhauser (2009),
# Table 1 (central values; the storm base of protected coasts is "a few
# metres" and must be given)
WAVE_SETTINGS = {'ocean_margin': (30.0, 150.0), 'epeiric_basin': (8.0, 30.0),
                 'shallow_clastic_sea': (6.0, 15.0),
                 'protected_coast': (1.0, None)}


def effective_wave_base(period):
    """Effective wave base (m) of waves of a period (s): one third of the
    deep-water wavelength g T^2 / (2 pi) (Immenhauser 2009, eq. 4 and
    Table 1)"""
    return 9.81 * period * period / (2.0 * 3.141592653589793) / 3.0


def _read_classes(r, t, s):
    """[paleoEnvironment.classes]"""
    v = t.find('classes')
    if v is None:
        return
    name = 'paleoEnvironment.classes'
    ct = r.single(v, name, _CLASSES_KEYS)
    c = Classes()
    preset = (None, None)
    if ct.find('wave_setting') is not None:
        x = r.string(ct.find('wave_setting'), 'wave_setting').lower()
        if x not in WAVE_SETTINGS:
            r.fail(ct.find('wave_setting'), f'[{name}]: wave_setting must '
                   'be one of: ' + ', '.join(WAVE_SETTINGS))
        c.wave_setting = x
        preset = WAVE_SETTINGS[x]
    for i, which in enumerate(('fair_weather', 'storm')):
        base = ct.find(f'{which}_wave_base')
        period = ct.find(f'{which}_wave_period')
        if base is not None:
            val = float(r.number(base, f'{which}_wave_base'))
        elif period is not None:
            t_ = float(r.number(period, f'{which}_wave_period'))
            if t_ <= 0:
                r.fail(period, f'[{name}]: {which}_wave_period must be '
                       'above 0')
            val = effective_wave_base(t_)
        elif preset[i] is not None:
            val = preset[i]
        else:
            r.fail(v, f'[{name}]: give {which}_wave_base (m below sea '
                   f'level), {which}_wave_period (s) or a wave_setting; '
                   'wave-base depths vary with the basin')
        setattr(c, f'{which}_wave_base', val)
    if ct.find('slope_angle') is not None:
        c.slope_angle = float(r.number(ct.find('slope_angle'),
                                       'slope_angle'))
    e = ct.find('open_edges')
    if e is not None:
        if not e.is_array():
            r.fail(e, f'[{name}]: open_edges must be a list of edges, e.g. '
                   '["east"] ([] for none)')
        edges = []
        for it in e.items:
            x = r.string(it, 'open_edges').lower()
            if x not in _EDGES:
                r.fail(it, 'open_edges must name edges: ' + ', '.join(_EDGES))
            edges.append(x)
        c.open_edges = tuple(dict.fromkeys(edges))
    if not 0 < c.fair_weather_wave_base <= c.storm_wave_base:
        r.fail(v, f'[{name}]: the wave bases must be above 0 m with '
               'fair_weather_wave_base <= storm_wave_base')
    if not 0 < c.slope_angle < 90:
        r.fail(v, f'[{name}]: slope_angle must be between 0 and 90 degrees')
    s.classes = c
