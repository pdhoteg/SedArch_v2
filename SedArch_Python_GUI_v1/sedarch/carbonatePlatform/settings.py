"""Settings of carbonatePlatform and their reading from the run file.

[carbonatePlatform]
  insolation = 400              # W/m2 at the sea surface
  insolation_curve = [[0, 400]] # [ka, W/m2] (optional; replaces insolation)
  cellular_every = 1            # steps between moves of the automaton
  random_seed = 1               # of the random start of the automaton
  survive = [4, 10]             # neighbours of the same factory for a held
                                #   node to stay held
  colonise = [6, 10]            # neighbours of a factory for an empty node
                                #   to be taken by it
  edges = "mirror"              # beyond the grid: "mirror" (reflected),
                                #   "wrap" (periodic) or "closed" (empty);
                                #   or one per axis, ["mirror", "wrap"]
                                #   (x, y); the active layer crosses only
                                #   wrapped edges
  on_exposure = "nothing"       # nodes at or above sea level: "nothing"
                                #   (the automaton ignores the sea),
                                #   "dormant" (left out of the move and the
                                #   counts; the factory resumes when the
                                #   node floods again: Burgess 2013) or
                                #   "empty" (left out, emptied)
  exposure_at = "start"         # sea level at which the automaton finds
                                #   the dry nodes and the water depths:
                                #   "start" of the step or its "end" (after
                                #   the step's rise, as CarboCAT, where a
                                #   platform kept up to sea level is wet)
  neighbour_depth_limit = 0     # m: a neighbour whose water depth differs
                                #   by d counts 1 - d / limit (1 above 0.9,
                                #   0 beyond the limit); 0: all count 1
  production_curve = [[0, 1]]   # [ka, factor] on all production (optional)
  occupancy = "automaton"       # or "wave_energy": each node is held by the
                                #   factory whose wave_energy_optimum is
                                #   nearest the wave energy of the node
  settling_half_life = 0        # ka: > 0 turns the active layer on: what
                                #   the factories make and what breaks down
                                #   moves over the sea floor and settles
                                #   with this half-life (0: laid in place)
  breakdown_rate = 0            # m/ka of the platform's own sediment taken
                                #   back into the active layer from the top
                                #   of the deposit, under water
  statistics = false            # facies statistics of the deposition in
                                #   the log (Burgess 2013) and the map
                                #   CARB_FACIES of each step
  statistics_node = [25, 25]    # node (ix, iy, from 0) whose unit
                                #   thicknesses are tested against an
                                #   exponential (default: the centre)
  statistics_threshold = 0.001  # m: a step deposits a facies where the
                                #   platform lays more than this
  statistics_shuffles = 5000    # shuffled successions of the order test of
                                #   the units at statistics_node (Burgess
                                #   2016); 0: no order test
  tidal_range = 0               # m: statistics class what is laid in
                                #   shallower water as intertidal and
                                #   above sea level as supratidal (Xi and
                                #   Burgess 2022: 1 m); 0: the factories
  shallowest_production = 0     # m: no growth in shallower water (Burgess
                                #   et al. 2001, Xi and Burgess 2022: 1 m,
                                #   the intertidal zone); 0: off
  onshore_transport = "none"    # "straight" or "refracted": a share of what
                                #   each node makes (transport_fraction) is
                                #   carried landward over deeper water and
                                #   laid where the water is shallower than a
                                #   depth drawn for it (Burgess et al. 2001;
                                #   Xi and Burgess 2022); needs
                                #   settling_half_life = 0
  onshore_direction = "north"   # landward: "north" (+y), "south", "east"
                                #   (+x) or "west"; the landward edge passes
                                #   nothing on (what finds no room stays
                                #   at its source)
  wave_length = 50              # m: waves whose speed (Xi and Burgess, eq.
                                #   1) bends the "refracted" path
  refraction_sensitivity = 5    # F of their eqs 2-4: small bends the path
                                #   strongly towards the shallows
  deposit_depth = [0.5, 0.25]   # m: mean and spread (normal) of the water
                                #   depth under which carried sediment is
                                #   laid, read from their Fig. 1C; below 0
                                #   it is laid on land (rare storms)
  flow_stress = 0               # Pa at the sea surface of the flow that
  flow_stress_depth = 10        #   entrains (falls as e^(-w / depth), m;
                                #   Masiero et al. 2020)
[[carbonatePlatform.factory]]   # one per carbonate factory
  name = "euphotic"             # letters, digits and _ (map names)
  sediment = 3                  # sediment class it lays down
  max_rate = 0.5                # m/ka at saturating light
  extinction = 0.8              # 1/m: light extinction with depth
  saturation = 60               # W/m2: light at which growth saturates
  cellular = true               # takes part in the automaton: grows only
                                #   where it holds the node
  pelagic = false               # grows over the whole water column:
                                #   max_rate is then per m of water (1/ka)
  profile = "light"             # or "bell": max_rate / (1 + |(w - peak_depth)
  peak_depth = 0                #   / width|^(2 sharpness)) at depth w
  width = 10                    #   (m, m, -)
  sharpness = 2
  survive = [4, 10]             # this factory's own ranges (default: those
  colonise = [6, 10]            #   of [carbonatePlatform])
  reach = 2                     # cells: the square is (2 reach + 1)^2
  max_depth = 60                # m: deeper it can neither hold nor take a
                                #   node; "light": where its depth factor
                                #   falls to 1e-6 (as CarboCAT)
  neighbour_production = [4, 7, 10]  # like neighbours: production rises
                                #   linearly from 0 below the first to 1
                                #   at the second, falls to 0 above the
                                #   third (Burgess 2013)
  wave_energy = [0, 50]         # wave energy of [[wave]] (WAVE_ERG_MAP):
                                #   outside it the factory can neither
                                #   hold nor take a node
  wave_energy_optimum = 10      # (occupancy = "wave_energy")
  transported_sediment = 3      # class it settles as from the active layer
                                #   (default: sediment)
  slope_transport = 0           # m/ka: speed down the sea floor per unit
                                #   slope of its sediment in the active layer
  drift_speed = 0               # m/ka: wave drift A e^(-k w) tanh(k w)
  drift_decay = 0.1             #   at water depth w, k (1/m)
  drift_direction = "up_slope"  #   towards the shallows, or the azimuth
                                #   (degrees, 0 = +y, 90 = +x) it goes to
  transport_fraction = 0        # share of what it makes that the onshore
                                #   transport may carry (Masiero et al.
                                #   2020; Xi and Burgess 2022: 0.5)
  grain_size = 0.0005           # m: with repose_angle, the entrainment
  repose_angle = 30             #   threshold drho g D sin(angle) (Warrlich
                                #   et al. 2002, eq. 20) that the slope and
                                #   flow stresses must pass; no grain_size:
                                #   no threshold

Onshore transport: entrained where drho g D |grad| (slope) + flow_stress
e^(-w / flow_stress_depth) > drho g D sin(repose_angle), drho = 1685
kg/m3 (calcite less sea water). The path goes one row landward a step,
straight, or across by tan(theta), theta = [atan(v(i-1) - v(i)) +
atan(v(i) - v(i+1))] / (2 F), v = sqrt(g L / 2 pi) tanh(2 pi w / L) at
the lateral neighbours (Xi and Burgess 2022, eqs 1-4). Where the water
is shallower than the drawn depth d the sediment fills up to sea level
and the rest goes on; when d < 0 (storms) it crosses all the water and
fills the land from the shoreline up to -d above sea level; what finds no
room before the landward edge stays where it was made.

Production (Bosscher and Schlager 1992): P = max_rate tanh(I e^(-k w) /
I_k) at water depth w > 0, nothing above sea level; pelagic factories
P = max_rate x the integral of tanh(I e^(-k z) / I_k) from z = 0 to w.
The automaton is the one of Burgess (2013), as Hidding et al. (2026)
give it.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

import numpy as np

EDGES = ('mirror', 'wrap', 'closed')
EXPOSURES = ('nothing', 'dormant', 'empty')
EXPOSURE_TIMES = ('start', 'end')
OCCUPANCIES = ('automaton', 'wave_energy')
PROFILES = ('light', 'bell')
ONSHORE = ('none', 'straight', 'refracted')
LANDWARD = ('north', 'south', 'east', 'west')
DRHO = 1685.0   # kg/m3: calcite (2710) less sea water (1025)

_KEYS = ('insolation', 'insolation_curve', 'cellular_every', 'random_seed',
         'survive', 'colonise', 'edges', 'factory', 'on_exposure',
         'neighbour_depth_limit', 'production_curve', 'occupancy',
         'settling_half_life', 'breakdown_rate', 'statistics',
         'statistics_node', 'statistics_threshold', 'exposure_at',
         'statistics_shuffles', 'shallowest_production', 'tidal_range',
         'onshore_transport', 'onshore_direction', 'wave_length',
         'refraction_sensitivity', 'deposit_depth', 'flow_stress',
         'flow_stress_depth')
_FACTORY_KEYS = ('name', 'sediment', 'max_rate', 'extinction', 'saturation',
                 'cellular', 'pelagic', 'profile', 'peak_depth', 'width',
                 'sharpness', 'survive', 'colonise', 'reach', 'max_depth',
                 'neighbour_production', 'wave_energy',
                 'wave_energy_optimum', 'transported_sediment',
                 'slope_transport', 'drift_speed', 'drift_decay',
                 'drift_direction', 'transport_fraction', 'grain_size',
                 'repose_angle')


@dataclass
class Factory:
    name: str = ''
    sediment: int = 0
    max_rate: float = 0.0     # m/ka (pelagic: 1/ka)
    extinction: float = 0.0   # 1/m
    saturation: float = 1.0   # W/m2
    cellular: bool = True
    pelagic: bool = False
    profile: str = 'light'
    peak_depth: float = 0.0   # m (bell)
    width: float = 10.0       # m (bell)
    sharpness: float = 2.0    # (bell)
    survive: tuple | None = None    # default: the platform's
    colonise: tuple | None = None
    reach: int = 2
    max_depth: float | str | None = None   # m, 'light' or None
    neighbour_production: tuple | None = None   # (min, optimum, max)
    wave_energy: tuple | None = None        # (low, high) W/m2
    wave_energy_optimum: float | None = None
    transported_sediment: int | None = None
    slope_transport: float = 0.0    # m/ka per unit slope
    drift_speed: float = 0.0        # m/ka
    drift_decay: float = 0.1        # 1/m
    drift_direction: object = 'up_slope'   # or azimuth (degrees)
    transport_fraction: float = 0.0
    grain_size: float | None = None  # m
    repose_angle: float = 30.0       # degrees


@dataclass
class PlatformSettings:
    on: bool = False
    insolation: float = 400.0
    insolation_curve: np.ndarray | None = None  # complex ka + i W/m2
    cellular_every: int = 1
    random_seed: int = 1
    survive: tuple = (4, 10)
    colonise: tuple = (6, 10)
    edges: str = 'mirror'
    edges_xy: tuple = ('mirror', 'mirror')   # x, y
    on_exposure: str = 'nothing'
    exposure_at: str = 'start'
    neighbour_depth_limit: float = 0.0
    production_curve: np.ndarray | None = None
    occupancy: str = 'automaton'
    settling_half_life: float = 0.0   # ka; 0: no active layer
    breakdown_rate: float = 0.0       # m/ka
    statistics: bool = False
    statistics_node: tuple | None = None   # (ix, iy); None: the centre
    statistics_threshold: float = 0.001    # m laid in a step
    statistics_shuffles: int = 5000        # order test (0: none)
    shallowest_production: float = 0.0     # m
    tidal_range: float = 0.0               # m; 0: no peritidal classes
    onshore_transport: str = 'none'
    onshore_direction: str = 'north'
    wave_length: float = 50.0              # m
    refraction_sensitivity: float = 5.0
    deposit_depth: tuple = (0.5, 0.25)     # m (mean, spread)
    flow_stress: float = 0.0               # Pa
    flow_stress_depth: float = 10.0        # m
    factories: list = field(default_factory=list)

    @property
    def cellular(self):
        return any(f.cellular for f in self.factories)


def platform_on(s) -> bool:
    return bool(s.on) and bool(s.factories)


def _range(r, v, what, n=2, most=120):
    x = [float(a) for a in r.vector(v, what)]
    if len(x) != n or any(b < a for a, b in zip(x, x[1:])) or x[0] < 0 \
            or x[-1] > most or any(a != int(a) for a in x):
        r.fail(v, f'{what} must be {n} whole numbers from 0 to {most}, '
               'not decreasing (neighbours in the square)')
    return tuple(int(a) for a in x)


def _choice(r, t, key, names, obj):
    if t.find(key) is not None:
        e = r.string(t.find(key), key).lower()
        if e not in names:
            r.fail(t.find(key), f'{key} must be one of: ' + ', '.join(names))
        setattr(obj, key, e)


def read_platform(r, root, cfg):
    """Read [carbonatePlatform] (r: config._Reader) into cfg.platform"""
    v = root.find('carbonatePlatform')
    if v is None:
        return
    s = cfg.platform
    s.on = True
    t = r.single(v, 'carbonatePlatform', _KEYS)
    for k in ('insolation',):
        if t.find(k) is not None:
            s.insolation = float(r.number(t.find(k), k))
            if s.insolation < 0:
                r.fail(t.find(k), f'{k} must be 0 or more')
    if t.find('insolation_curve') is not None:
        c = r.curve(t.find('insolation_curve'), 'insolation_curve')
        if np.any(c.imag < 0) or np.any(np.diff(c.real) <= 0):
            r.fail(t.find('insolation_curve'), 'insolation_curve: times must '
                   'increase and insolation be 0 or more')
        s.insolation_curve = c
    for k in ('cellular_every', 'random_seed'):
        x = t.find(k)
        if x is not None:
            a = float(r.number(x, k))
            if a != int(a) or a < (1 if k == 'cellular_every' else 0):
                r.fail(x, f'{k} must be a whole number' +
                       (' of 1 or more' if k == 'cellular_every' else
                        ' of 0 or more'))
            setattr(s, k, int(a))
    for k in ('survive', 'colonise'):
        if t.find(k) is not None:
            setattr(s, k, _range(r, t.find(k), k))
    x = t.find('edges')
    if x is not None:
        if x.is_string():
            _choice(r, t, 'edges', EDGES, s)
            s.edges_xy = (s.edges, s.edges)
        else:
            items = x.items if x.is_array() else []
            e = [r.string(a, 'edges').lower() for a in items]
            if len(e) != 2 or any(a not in EDGES for a in e):
                r.fail(x, 'edges must be one of ' + ', '.join(EDGES) +
                       ' or two of them (x, y)')
            s.edges_xy = (e[0], e[1])
            s.edges = e[0] if e[0] == e[1] else f'{e[0]} in x, {e[1]} in y'
    _choice(r, t, 'on_exposure', EXPOSURES, s)
    _choice(r, t, 'exposure_at', EXPOSURE_TIMES, s)
    _choice(r, t, 'occupancy', OCCUPANCIES, s)
    for k in ('settling_half_life', 'breakdown_rate'):
        x = t.find(k)
        if x is not None:
            setattr(s, k, float(r.number(x, k)))
            if getattr(s, k) < 0:
                r.fail(x, f'{k} must be 0 or more')
    if t.find('statistics') is not None:
        s.statistics = r.flag(t.find('statistics'), 'statistics')
    x = t.find('statistics_node')
    if x is not None:
        a = [float(b) for b in r.vector(x, 'statistics_node')]
        if len(a) != 2 or any(b != int(b) or b < 0 for b in a):
            r.fail(x, 'statistics_node must be two node numbers (ix, iy) '
                   'from 0')
        s.statistics_node = (int(a[0]), int(a[1]))
    x = t.find('statistics_threshold')
    if x is not None:
        s.statistics_threshold = float(r.number(x, 'statistics_threshold'))
        if s.statistics_threshold < 0:
            r.fail(x, 'statistics_threshold must be 0 or more')
    x = t.find('statistics_shuffles')
    if x is not None:
        v = float(r.number(x, 'statistics_shuffles'))
        if v < 0 or v != int(v):
            r.fail(x, 'statistics_shuffles must be a whole number, 0 or '
                      'more')
        s.statistics_shuffles = int(v)
    _choice(r, t, 'onshore_transport', ONSHORE, s)
    _choice(r, t, 'onshore_direction', LANDWARD, s)
    for k, lo in (('shallowest_production', 0.0), ('flow_stress', 0.0),
                  ('tidal_range', 0.0)):
        x = t.find(k)
        if x is not None:
            setattr(s, k, float(r.number(x, k)))
            if getattr(s, k) < lo:
                r.fail(x, f'{k} must be 0 or more')
    for k in ('wave_length', 'refraction_sensitivity', 'flow_stress_depth'):
        x = t.find(k)
        if x is not None:
            setattr(s, k, float(r.number(x, k)))
            if getattr(s, k) <= 0:
                r.fail(x, f'{k} must be above 0')
    x = t.find('deposit_depth')
    if x is not None:
        a = [float(b) for b in r.vector(x, 'deposit_depth')]
        if len(a) != 2 or a[1] < 0:
            r.fail(x, 'deposit_depth must be [mean, spread] (m), spread 0 '
                   'or more')
        s.deposit_depth = (a[0], a[1])
    x = t.find('neighbour_depth_limit')
    if x is not None:
        s.neighbour_depth_limit = float(r.number(x, 'neighbour_depth_limit'))
        if s.neighbour_depth_limit < 0:
            r.fail(x, 'neighbour_depth_limit must be 0 or more')
    if t.find('production_curve') is not None:
        c = r.curve(t.find('production_curve'), 'production_curve')
        if np.any(c.imag < 0) or np.any(np.diff(c.real) <= 0):
            r.fail(t.find('production_curve'), 'production_curve: times '
                   'must increase and factors be 0 or more')
        s.production_curve = c
    fv = t.find('factory')
    items = [] if fv is None else (fv.items if fv.is_array() else [fv])
    if not items:
        r.fail(v, '[carbonatePlatform] needs one or more '
               '[[carbonatePlatform.factory]]')
    names = []
    for i, it in enumerate(items):
        name = f'carbonatePlatform.factory {i + 1}'
        ft = r.table(it, name, _FACTORY_KEYS)
        if ft.find('name') is None or ft.find('sediment') is None or \
                ft.find('max_rate') is None:
            r.fail(it, f'[[{name}]]: give name, sediment and max_rate')
        f = Factory()
        f.name = r.string(ft.find('name'), 'name')
        if not re.fullmatch(r'[A-Za-z][A-Za-z0-9_]*', f.name):
            r.fail(ft.find('name'), 'name must be letters, digits and _, '
                   'starting with a letter')
        if f.name.lower() in names:
            r.fail(ft.find('name'), f'factory name {f.name} is used twice')
        names.append(f.name.lower())
        f.sediment = int(r.number(ft.find('sediment'), 'sediment'))
        for k in ('max_rate', 'extinction', 'saturation', 'peak_depth',
                  'width', 'sharpness', 'wave_energy_optimum',
                  'slope_transport', 'drift_speed', 'drift_decay',
                  'transport_fraction', 'grain_size', 'repose_angle'):
            x = ft.find(k)
            if x is not None:
                setattr(f, k, float(r.number(x, k)))
        if f.max_rate < 0 or f.extinction < 0:
            r.fail(it, f'[[{name}]]: max_rate and extinction must be 0 or '
                   'more')
        if f.saturation <= 0 or f.width <= 0 or f.sharpness <= 0:
            r.fail(it, f'[[{name}]]: saturation, width and sharpness must be '
                   'above 0')
        if not 0 <= f.transport_fraction <= 1:
            r.fail(it, f'[[{name}]]: transport_fraction must be from 0 to 1')
        if f.grain_size is not None and f.grain_size <= 0:
            r.fail(it, f'[[{name}]]: grain_size must be above 0')
        if not 0 < f.repose_angle < 90:
            r.fail(it, f'[[{name}]]: repose_angle must be between 0 and 90')
        for k in ('cellular', 'pelagic'):
            if ft.find(k) is not None:
                setattr(f, k, r.flag(ft.find(k), k))
        if f.slope_transport < 0 or f.drift_speed < 0 or \
                f.drift_decay <= 0:
            r.fail(it, f'[[{name}]]: slope_transport and drift_speed must '
                   'be 0 or more, drift_decay above 0')
        x = ft.find('drift_direction')
        if x is not None:
            if x.is_string():
                if r.string(x, 'drift_direction').lower() != 'up_slope':
                    r.fail(x, 'drift_direction must be "up_slope" or an '
                           'azimuth (degrees)')
                f.drift_direction = 'up_slope'
            else:
                f.drift_direction = float(r.number(x, 'drift_direction'))
        x = ft.find('transported_sediment')
        if x is not None:
            a = float(r.number(x, 'transported_sediment'))
            if a != int(a) or a < 1:
                r.fail(x, 'transported_sediment must be a sediment number')
            f.transported_sediment = int(a)
        _choice(r, ft, 'profile', PROFILES, f)
        if f.profile == 'bell' and f.pelagic:
            r.fail(it, f'[[{name}]]: a pelagic factory needs the light '
                   'profile')
        x = ft.find('reach')
        if x is not None:
            a = float(r.number(x, 'reach'))
            if a != int(a) or not 1 <= a <= 5:
                r.fail(x, 'reach must be a whole number from 1 to 5')
            f.reach = int(a)
        most = (2 * f.reach + 1) ** 2 - 1
        for k in ('survive', 'colonise'):
            if ft.find(k) is not None:
                setattr(f, k, _range(r, ft.find(k), k, 2, most))
        if ft.find('neighbour_production') is not None:
            f.neighbour_production = _range(
                r, ft.find('neighbour_production'), 'neighbour_production',
                3, most)
        x = ft.find('max_depth')
        if x is not None:
            if x.is_string():
                if r.string(x, 'max_depth').lower() != 'light':
                    r.fail(x, 'max_depth must be a depth (m) or "light"')
                f.max_depth = 'light'
            else:
                f.max_depth = float(r.number(x, 'max_depth'))
        x = ft.find('wave_energy')
        if x is not None:
            w = [float(a) for a in r.vector(x, 'wave_energy')]
            if len(w) != 2 or not 0 <= w[0] <= w[1]:
                r.fail(x, 'wave_energy must be [low, high], 0 <= low <= '
                       'high')
            f.wave_energy = tuple(w)
        if f.pelagic and ft.find('cellular') is None:
            f.cellular = False
        s.factories.append(f)
    if sum(f.cellular for f in s.factories) > 120:
        r.fail(v, '[carbonatePlatform]: at most 120 cellular factories')
    if s.occupancy == 'wave_energy' and any(
            f.cellular and f.wave_energy_optimum is None
            for f in s.factories):
        r.fail(v, '[carbonatePlatform]: occupancy = "wave_energy" needs a '
               'wave_energy_optimum for every cellular factory')
    onshore = s.onshore_transport != 'none'
    if s.settling_half_life <= 0 and (s.breakdown_rate > 0 or any(
            f.slope_transport > 0 or f.drift_speed > 0
            or (f.transported_sediment is not None and not onshore)
            for f in s.factories)):
        r.fail(v, '[carbonatePlatform]: breakdown_rate, slope_transport, '
               'drift_speed and transported_sediment need the active '
               'layer (settling_half_life > 0)')
    if onshore and s.settling_half_life > 0:
        r.fail(v, '[carbonatePlatform]: onshore_transport needs '
               'settling_half_life = 0 (no active layer)')
    if onshore and not any(f.transport_fraction > 0 for f in s.factories):
        r.fail(v, '[carbonatePlatform]: onshore_transport needs a factory '
               'with transport_fraction above 0')
    for f in s.factories:
        if f.transported_sediment is None:
            f.transported_sediment = f.sediment
        if f.survive is None:
            f.survive = s.survive
        if f.colonise is None:
            f.colonise = s.colonise
