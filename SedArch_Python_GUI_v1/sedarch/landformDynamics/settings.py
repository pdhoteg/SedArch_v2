"""Settings of landformDynamics and their reading from the run file.

[landformDynamics]
  edge = "extrapolate" | "closed" | "fixed"
  rain = 1                      # m/a, on the land
  substeps = 1                  # time steps per SedArch (sub-)step
  routing_depth_limit = 0       # m below sea level where the offshore
                                # sediment stops (0: no limit)
  fill_initial_depressions = false
[landformDynamics.rivers]
  erodibility = 0               # K, rate per a with (P A) in m3/a
  area_exponent = 0.5
  slope_exponent = 1
  deposit = true
  floodplain_slope = 0          # m/m
  floodplain_share = 0          # 0 to 1
  lake_fill_limit = 0           # m per step (0: no limit)
[landformDynamics.offshore]
  passes = 0
  pass_share = 0.5              # 0 to 1: share passed on at each pass
  spreading_diffusivity = 0     # m2/ka
[landformDynamics.creep]
  land_diffusivity = 0          # m2/ka
  seafloor_diffusivity = 0      # m2/ka
"""

from __future__ import annotations

from dataclasses import dataclass, field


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


@dataclass
class OffshoreSettings:
    passes: int = 0
    pass_share: float = 0.5
    spreading_diffusivity: float = 0.0


@dataclass
class CreepSettings:
    land_diffusivity: float = 0.0
    seafloor_diffusivity: float = 0.0


@dataclass
class LandformSettings:
    on: bool = False
    edge: int = 0
    rain: float = 1.0
    substeps: int = 1
    routing_depth_limit: float = 0.0
    fill_initial_depressions: bool = False
    rivers: RiverSettings = field(default_factory=RiverSettings)
    offshore: OffshoreSettings = field(default_factory=OffshoreSettings)
    creep: CreepSettings = field(default_factory=CreepSettings)


_TOP = {'edge', 'rain', 'substeps', 'routing_depth_limit',
        'fill_initial_depressions', 'rivers', 'offshore', 'creep'}
_RIVERS = ('erodibility', 'area_exponent', 'slope_exponent',
           'floodplain_slope', 'floodplain_share', 'lake_fill_limit')
_OFFSHORE = ('passes', 'pass_share', 'spreading_diffusivity')
_CREEP = ('land_diffusivity', 'seafloor_diffusivity')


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
    for k in ('rain', 'routing_depth_limit'):
        if t.find(k) is not None:
            setattr(s, k, float(r.number(t.find(k), k)))
    if t.find('substeps') is not None:
        s.substeps = int(r.number(t.find('substeps'), 'substeps'))
    if t.find('fill_initial_depressions') is not None:
        s.fill_initial_depressions = r.flag(
            t.find('fill_initial_depressions'), 'fill_initial_depressions')
    for name, keys, obj in (('rivers', _RIVERS, s.rivers),
                            ('offshore', _OFFSHORE, s.offshore),
                            ('creep', _CREEP, s.creep)):
        sub = t.find(name)
        if sub is None:
            continue
        known = set(keys) | ({'deposit'} if name == 'rivers' else set())
        st = r.single(sub, f'landformDynamics.{name}', known)
        for k in keys:
            if st.find(k) is not None:
                x = float(r.number(st.find(k), k))
                setattr(obj, k, int(x) if k == 'passes' else x)
        if name == 'rivers' and st.find('deposit') is not None:
            obj.deposit = r.flag(st.find('deposit'), 'deposit')
    _check(r, t, s)


def _check(r, t, s):
    rv, of, cr = s.rivers, s.offshore, s.creep
    bad = []
    if s.rain <= 0:
        bad.append('rain must be above 0')
    if s.substeps < 1:
        bad.append('substeps must be 1 or more')
    if s.routing_depth_limit < 0:
        bad.append('routing_depth_limit must be 0 or more')
    if rv.erodibility < 0 or rv.area_exponent < 0 or rv.slope_exponent <= 0:
        bad.append('rivers: erodibility and area_exponent must be 0 or '
                   'more, slope_exponent above 0')
    if rv.floodplain_slope < 0 or not 0 <= rv.floodplain_share <= 1 or \
            rv.lake_fill_limit < 0:
        bad.append('rivers: floodplain_slope and lake_fill_limit must be 0 '
                   'or more, floodplain_share 0 to 1')
    if of.passes < 0 or not 0 <= of.pass_share <= 1 or \
            of.spreading_diffusivity < 0:
        bad.append('offshore: passes and spreading_diffusivity must be 0 '
                   'or more, pass_share 0 to 1')
    if cr.land_diffusivity < 0 or cr.seafloor_diffusivity < 0:
        bad.append('creep: diffusivities must be 0 or more')
    if bad:
        r.fail(t, '[landformDynamics]: ' + '; '.join(bad))
