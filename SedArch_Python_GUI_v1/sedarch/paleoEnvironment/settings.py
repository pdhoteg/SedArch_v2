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
[[paleoEnvironment.interaction]]
  producer = "corals"           # the producer affected
  by = "rudists"                # the producer that affects it
  rate = -100                   # 1/ka per unit population of `by`
                                # (+ helps, - harms)
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

from .producers import COMBINES, FACTOR_KEYS

CAPACITIES = ('suitability', 'full')
_KEYS = ('combine', 'lime_mud_sediment', 'producer', 'interaction')
_PRODUCER_KEYS = ('name', 'sediment', 'growth_rate', 'crowding',
                  'carrying_capacity', 'death_rate', 'production',
                  'mud_production', 'mud_harm', 'clastic_harm',
                  'critical_clastic_rate', 'seed', 'initial') + FACTOR_KEYS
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
    # trapezoids (A, B, C, D) by factor key; depth always given
    factors: dict = field(default_factory=dict)


@dataclass
class EnvironmentSettings:
    on: bool = False
    combine: str = 'minimum'
    lime_mud_sediment: int = 0
    producers: list = field(default_factory=list)
    # (affected index, by index, rate 1/ka)
    interactions: list = field(default_factory=list)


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
    if not s.producers:
        r.fail(v, '[paleoEnvironment]: give one or more '
               '[[paleoEnvironment.producer]]')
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
