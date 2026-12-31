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
"""Run settings: a TOML run file read into typed settings.

`read_run(path, folder)` checks the run file (unknown keys, wrong types,
grid sizes, `include` files) and returns a `RunConfig`. Numbers are kept as
engine floats (numerics.REAL), curves as Curve objects (core/curves.py),
maps as (nx, ny) grids indexed (ix, iy) with iy = 0 the south row.

Relative paths in a run file start from `folder` ("" = the current folder).
"""

from __future__ import annotations

import io
import os
import re
from dataclasses import dataclass, field

import numpy as np

from .core.curves import Curve, CurveError
from .errors import InputError
from .io import toml
from .io.grid_file import GridFile, has_extension, is_grid_path, read_grid_file
from .io.numbers import parse_int, parse_prefix, same_real
from .io.surface_import import (GridGeometry, read_polylines,
                                read_surface_points, regrid_surface)
from .io.toml import TABLE, TomlError, Value
from .landformDynamics.settings import LandformSettings, read_landform
from .highEnergyEvents.settings import EventSettings, read_events
from .paleoEnvironment.classes import NAMES as ENV_CLASS_NAMES
from .paleoEnvironment.settings import EnvironmentSettings, read_environment
from .carbonatePlatform.settings import PlatformSettings, read_platform
from .numerics import COMPLEX, REAL


# ---------------------------------------------------------------- settings

@dataclass
class GridSettings:
    cellside: REAL = REAL(100.0)
    xorigin: REAL = REAL(0.0)
    yorigin: REAL = REAL(0.0)
    rotation: REAL = REAL(0.0)
    nx: int = 0
    ny: int = 0
    origin_given: bool = False  # xorigin or yorigin given


@dataclass
class TimeSettings:
    start: REAL | None = None
    sealevel: REAL | None = None
    step_duration: REAL = REAL(1.0)
    step_count: REAL = REAL(1.0)
    sealevel_curve: Curve = field(default_factory=Curve)
    # Sub-steps of each layer step (stage 7 eq. 3): every process acts in
    # each, structure at its end or start; [structure] substeps is the same
    substeps: int = 1


@dataclass
class TestingSettings:
    """[testing]: switches that bring back rules of stage 6, for the
    comparison of the results only (model/loop.py)"""
    # No balance passes (eqs. 1 and 6 not checked): only to time the rest
    # of the loop against the stage 6 code (validation/loop_benchmarks.py,
    # test 16); a run with it is not checked
    no_balance: bool = False
    # Largest shake of the starting surface, m (the check run, section 2.4
    # of the stage 7 specification; set by --check-shake, not by the file)
    start_shake: float = 0.0


@dataclass
class DispersionGroup:
    # m2/ka, of a size with mobility 1 (processes/slope_diffusion.py)
    diffusivity: REAL = REAL(0)
    factor: REAL | None = None  # Old key: diffusivity = 10000 factor
    mobility: np.ndarray | None = None  # One per sediment; None: the run's
    mobility_where: str = ''  # File and line of it, for messages
    level_curve: Curve = field(default_factory=Curve)
    time_curve: Curve = field(default_factory=Curve)
    map: np.ndarray | None = None
    wave_base: REAL = REAL(0)  # m below sea level; 0: no wave base
    wave_erosion_rate: REAL = REAL(0)  # m/ka above the wave base; 0: no cap
    shoreface_length: REAL = REAL(0)  # m from the shoreline to the base


@dataclass
class GrowthGroup:
    factor: REAL = REAL(0)
    sed_id: REAL = REAL(0)
    level_curve: Curve = field(default_factory=Curve)
    time_curve: Curve = field(default_factory=Curve)
    energy_curve: Curve = field(default_factory=Curve)
    clarity_curve: Curve = field(default_factory=Curve)
    # factor vs the largest speed of the waves at the bed (m/s); where the bed
    # is steeper than bed_speed_slope (degrees; None: nowhere) it is 1
    bed_speed_curve: Curve = field(default_factory=Curve)
    bed_speed_slope: REAL | None = None
    map: np.ndarray | None = None
    factory: str = ''  # carbonate factory preset ('' none)
    # Light law, eq. 1 of stage 6 (Bosscher and Schlager 1992); None: not
    # given. I_0 and I_k in the same unit, k in 1/m
    surface_light: REAL | None = None
    saturating_light: REAL | None = None
    light_extinction: REAL | None = None
    level_from_factory: bool = False  # level_curve filled by the preset

    def __setstate__(self, state):
        # Checkpoints from before bed_speed_curve do not have it
        self.__dict__.update({'bed_speed_curve': Curve()}, **state)


# Thinnest mixing layer of the bed (m), ASSUMED: about the size of the grains
# in it. The time of a run grows as 1 / mixing_depth.
MIN_MIXING_DEPTH = 1.0e-3

# Carbonate factory presets of [[growth]]: level curve (factor vs elevation
# above sea level) and clarity curve (factor vs turbidity, m/ka), set only
# where the group gives none
GROWTH_FACTORIES = {
    # Light saturation tanh(10 exp(-0.08 depth)) (Bosscher & Schlager 1992).
    # Since stage 6 the level curve of "tropical" is not used: growth takes
    # eq. 1 itself (processes/in_place_growth.py); the table stays as the
    # record of today's numbers and for its clarity curve
    'tropical': (
        [(-120, 0), (-100, 0.003), (-80, 0.017), (-60, 0.082), (-50, 0.181),
         (-40, 0.387), (-30, 0.72), (-20, 0.965), (-10, 1), (-1, 1),
         (0, 0)],
        [(0, 1), (0.02, 0.7), (0.1, 0.2), (0.3, 0)]),
    'cool_water': (
        [(-250, 0), (-150, 0.4), (-80, 0.9), (-40, 1), (-15, 1), (-5, 0.5),
         (0, 0)],
        [(0, 1), (0.1, 0.8), (0.5, 0.3), (1.5, 0)]),
    'mud_mound': (
        [(-300, 0), (-200, 0.5), (-120, 1), (-50, 1), (-20, 0.3), (-10, 0),
         (0, 0)],
        [(0, 1), (0.05, 0.6), (0.2, 0.2), (0.5, 0)]),
}


def growth_factory(g: GrowthGroup) -> bool:
    """Fill the empty level and clarity curves of g from its factory preset;
    False for an unknown name"""
    if g.factory not in GROWTH_FACTORIES:
        return False
    level, clarity = GROWTH_FACTORIES[g.factory]
    if not len(g.level_curve):
        g.level_curve = Curve.from_points(level)
        g.level_from_factory = True
    if not len(g.clarity_curve):
        g.clarity_curve = Curve.from_points(clarity)
    return True


@dataclass
class ChannelGroup:
    factor: REAL = REAL(0)
    event_period: REAL = REAL(0)
    event_duration: REAL = REAL(0)
    # Turbidity currents (processes/turbidity.py); 0: the default
    drag: REAL = REAL(0.004)  # c_D*, equilibrium bed friction
    spreading_angle: REAL = REAL(5)  # degrees, each side, where unconfined
    source_width: REAL = REAL(0)  # m; 0: one cell
    source_thickness: REAL = REAL(0)  # m; 0: from the inflow (ASSUMED Ri)
    mud_critical_stress: REAL = REAL(0.7)  # Pa, erosion of mud (ASSUMED)
    mud_erosion_rate: REAL = REAL(7e-5)  # kg m-2 s-1 (ASSUMED)
    # Mud just laid (Lake Apopka, Florida; ASSUMED for other mud)
    fresh_mud_stress: REAL = REAL(0.10)  # Pa
    fresh_mud_rate: REAL = REAL(0.09)  # kg N-1 s-1
    # Rivers (processes/rivers.py); groups with turbidity events ignore them
    flood_share: REAL = REAL(-1)  # I; below 0: rivers.FLOOD_SHARE
    mud_with_sand: REAL = REAL(1)  # Parker et al. (2008)
    avulsion_depths: REAL = REAL(0.8)  # Mohrig et al. (2000)
    mouth_bar_widths: REAL = REAL(10)  # Wright et al. (1974)
    bank_migration: REAL = REAL(0)  # k, share of the width per year
    old_bank_speed: REAL = REAL(1)
    bank_height: bool = True  # high banks and rock slow the bends
    mud_bank_speed: REAL = REAL(1)
    full_width: bool = False  # the bed as wide as the river, not one cell
    mud_plugs: bool = False  # loops cut off fill with mud
    belt_to_depth: bool = False  # the ground under the river becomes belt
    # down to its depth
    avulsion_above_plain: bool = False  # change of course by the height of
    # the bed above the plain, not by its rise since the course was taken
    flood_mud_length: REAL = REAL(0)  # m; 0: no flood mud on the plain
    flood_mud_far_share: REAL = REAL(0)  # C, given with the length
    given: tuple = ()  # the keys given in the run file
    where: str = ''  # File and line of sources, for messages
    # (values per source, sources): X, Y, flow, then one rate per sediment
    sources: np.ndarray = field(default_factory=lambda: np.zeros((0, 0), REAL))
    time_curve: Curve = field(default_factory=Curve)


@dataclass
class WaveGroup:
    factor: REAL = REAL(0)  # on the height; shoreface: share of the time
    # multiplies the sediment moved; 0: none. Not given: 1 (average) or 0
    sed_factor: REAL = REAL(0)
    sources: np.ndarray = field(default_factory=lambda: np.zeros((0, 0), REAL))
    time_curve: Curve = field(default_factory=Curve)


@dataclass
class TectonicsGroup:
    factor: REAL = REAL(0)
    map: np.ndarray | None = None
    time_curve: Curve = field(default_factory=Curve)


@dataclass
class FaultGroup:
    factor: REAL = REAL(0)
    type: int = 0
    rake: REAL = REAL(0)
    dip: REAL = REAL(0)
    hw_side: REAL = REAL(0)
    strike: REAL = REAL(0)
    hw_decay: REAL = REAL(0)
    fw_decay: REAL = REAL(0)
    fw_ratio: REAL = REAL(0)
    taper: int = 0
    # Points x + iy of the fault line (m)
    trace: np.ndarray = field(default_factory=lambda: np.zeros(0, COMPLEX))
    time_curve: Curve = field(default_factory=Curve)
    link_to: REAL = REAL(0)  # fault number (1-based) to link to, 0 none
    link_threshold: REAL = REAL(0)  # accumulated slip to link (m)
    lateral: bool = False  # the columns move horizontally
    lateral_decay: REAL = REAL(0)  # m, 0 rigid blocks
    profile: int = 0  # 1 decay, 2 inclined shear, 3 trishear, 4 elastic,
    # 5 fault bend, 6 detachment fold (0: decay)
    detachment_depth: REAL = REAL(0)
    shear_angle: REAL = REAL(0)
    tip_depth: REAL = REAL(0)
    trishear_angle: REAL = REAL(0)
    propagation: REAL = REAL(0)
    bottom_depth: REAL = REAL(0)
    flat_depth: REAL = REAL(0)
    fold_width: REAL = REAL(0)


@dataclass
class SheetFlowGroup:
    factor: REAL = REAL(0)  # discharge (m3/s) per unit of the source map
    time_curve: Curve = field(default_factory=Curve)
    map: np.ndarray | None = None  # source map


@dataclass
class StructureSettings:
    order: int = 0  # 0 faults and tectonics at the end of a step, 1 start
    substeps: REAL = REAL(1)
    fold_layers: bool = False  # buried layers fold with the fault profiles
    fold_depth_step: REAL = REAL(100)  # m
    stack_thrusts: bool = False  # thrusts carry their hanging wall over


@dataclass
class FlexureSettings:
    te: REAL = REAL(-1)  # elastic thickness (m); < 0: off; 0: local
    mantle_density: REAL = REAL(3300)
    sed_density: REAL = REAL(2300)
    water_density: REAL = REAL(1030)
    tect_density: REAL = REAL(0)
    young: REAL = REAL(7e10)
    poisson: REAL = REAL(0.25)
    te_map: np.ndarray | None = None  # elastic thickness map (m)
    plate_age: REAL = REAL(-1)  # Ma at the start; < 0: not given
    plate_age_map: np.ndarray | None = None
    isotherm: REAL = REAL(450)  # deg C above the surface: base of Te
    mantle_temperature: REAL = REAL(1300)  # deg C above the surface
    thermal_diffusivity: REAL = REAL(1e-6)  # m2/s
    edges: list = field(default_factory=lambda: ['open'] * 4)  # W E S N
    plate_spacing: REAL = REAL(0)  # m; 0: automatic
    update_interval: REAL = REAL(0)  # ka; 0: every step


@dataclass
class HorizontalMotion:
    start: REAL = REAL(0)  # ka
    end: REAL = REAL(0)  # ka
    east: np.ndarray | None = None  # m over the window, each node
    north: np.ndarray | None = None


@dataclass
class ThermalSettings:
    beta: np.ndarray | None = None  # stretching factor map (None: off)
    rift_end: REAL = REAL(0)  # ka
    tau: REAL = REAL(62800)  # ka
    e0: REAL = REAL(-1)  # m; < 0: default


@dataclass
class StreamPowerSettings:
    k: REAL = REAL(0)  # erodibility; 0: off
    m: REAL = REAL(0.5)
    n: REAL = REAL(1)
    runoff: REAL = REAL(0.5)  # m/a
    transport: REAL = REAL(1e6)
    sed_k: REAL = REAL(1)
    plume_length: REAL = REAL(2000)
    rain_gradient: REAL = REAL(0)  # rain increase per km of height
    wind_azimuth: REAL = REAL(0)  # wind from (degrees from north)
    windward: REAL = REAL(0)  # rain increase per unit of windward slope


@dataclass
class HillslopeSettings:
    diffusivity: REAL = REAL(0)  # m2/ka; 0: off
    critical_slope: REAL = REAL(0)  # m/m; 0: linear creep


@dataclass
class ThrustSequenceSettings:
    faults: np.ndarray = field(default_factory=lambda: np.zeros(0, REAL))
    rule: int = 0  # 1 slip, 2 taper (0: no sequence)
    slip: np.ndarray = field(default_factory=lambda: np.zeros(0, REAL))
    critical_taper: REAL = REAL(0)  # degrees


@dataclass
class WaveFrontSettings:
    """[wave_fronts]: the rule for the waves of the [[wave]] groups and the
    sediment they move. "average": processes/wave_power.py, no settings.
    "shoreface": processes/wave_fronts.py, wave_shoreface.py and
    wave_drift.py, with the settings below"""
    transport: str = 'average'
    neighbours: int = 0  # 0: fast marching; 4, 8 or 16: shortest paths
    roughness: REAL = REAL(-1)  # m; < 0: 2.5 x the mean grain diameter
    friction: REAL = REAL(0)  # wave friction factor; 0: Swart (1974)
    # None: breaking of irregular waves (Battjes and Janssen 1978); a number:
    # the sharp limit with this constant (Miche 1944), 0: no breaking
    limit: REAL | None = None
    breaker_index: REAL | None = None  # None: Battjes and Stive (1985)
    transport_efficiency: REAL = REAL(0.01)  # Ortiz and Ashton (2016)
    max_change: REAL = REAL(1)  # m of bed between two computations of waves
    onshore_efficiency: REAL = REAL(0)  # 0: no onshore drift
    # West, east, south, north: rule of the edge for the sediment the waves
    # move where it lies under water: open, offshore, side, pinned,
    # ghost or closed
    edges: list = field(default_factory=lambda: ['open'] * 4)


@dataclass
class WaveCurrentSettings:
    on: bool = False  # a [wave_currents] table is given
    transport_coefficient: REAL = REAL(0.39)  # k, CERC (1984); 0: no sand
    drag: REAL = REAL(0.010)  # C, Longuet-Higgins (1970)
    mixing: REAL = REAL(0.2)  # P, ASSUMED
    breaker_index: REAL = REAL(0.78)  # H_sb / h_b, McCowan (1894)
    # m, of the bed for the contours and slope (ASSUMED)
    bed_smoothing: REAL = REAL(200)
    # What the drift brings in over the west, east, south and north edge:
    # 'none', 'continues' (as the shore of the edge cells sends) or an array,
    # m3/s of each sediment (pores included, long-term mean)
    inflow: list = field(default_factory=lambda: ['none'] * 4)
    inflow_curve: list = field(  # by time (ka), multiplies the array
        default_factory=lambda: [Curve() for _ in range(4)])


@dataclass
class CompactionSettings:
    porosity: np.ndarray = field(default_factory=lambda: np.zeros(0, REAL))
    decay: np.ndarray = field(default_factory=lambda: np.zeros(0, REAL))


def _empty_vec():
    return np.zeros(0, REAL)


@dataclass
class SlopeFailureSettings:
    critical_angle: np.ndarray = field(default_factory=_empty_vec)  # degrees
    runout_angle: REAL = REAL(2)  # debris flows stop below (degrees)
    fine_diameter: REAL = REAL(0)  # finer grains run on (mm); 0: no
    turbidite_angle: REAL = REAL(0.5)  # the fines stop below (degrees)
    bedrock: bool = False  # the basement may fail too
    submarine_only: bool = False  # only nodes under the sea
    failure_depth: REAL = REAL(0)  # m of the column that sets the angle; 0: top layer


@dataclass
class KarstSettings:
    rate: REAL = REAL(0)  # soluble sediment dissolved (m/ka exposed); 0: off
    soluble: np.ndarray = field(default_factory=_empty_vec)  # 1 = SED1, ...
    cover: REAL = REAL(1)  # insoluble thickness (m) that stops dissolution
    time_curve: Curve = field(default_factory=Curve)


@dataclass
class CementationSettings:
    from_: np.ndarray = field(default_factory=_empty_vec)  # 1 = SED1, ...
    to: np.ndarray = field(default_factory=_empty_vec)  # cemented sediment
    marine_rate: REAL = REAL(0)  # part cemented per ka (1/ka)
    marine_depth: REAL = REAL(1)  # zone below the sea floor (m)
    marine_max_depth: REAL = REAL(30)  # deepest water (m)
    meteoric_rate: REAL = REAL(0)  # part cemented per ka (1/ka)
    meteoric_depth: REAL = REAL(10)  # zone below the surface (m)
    time_curve: Curve = field(default_factory=Curve)


@dataclass
class SaltSettings:
    thickness: REAL = REAL(0)  # salt thickness (m), or ...
    thickness_map: np.ndarray | None = None  # ... a map of it
    roof: REAL = REAL(0)  # overburden at the start (m), or ...
    roof_map: np.ndarray | None = None  # ... a map of it
    viscosity: REAL = REAL(1.0e19)  # Pa s
    load_spread: REAL = REAL(500)  # m
    salt_density: REAL = REAL(2200)  # kg/m3
    overburden_density: REAL = REAL(2300)
    water_density: REAL = REAL(1030)


@dataclass
class BackstripSettings:
    on: bool = False  # a [backstrip] table is given
    grain_density: np.ndarray = field(default_factory=_empty_vec)  # kg/m3
    mantle_density: REAL = REAL(3300)
    water_density: REAL = REAL(1030)


@dataclass
class BedrockUnit:
    base: REAL = REAL(0)  # elevation of the base (m), or ...
    base_map: np.ndarray | None = None  # ... a map of it
    erodibility: REAL = REAL(0)  # times the [stream_power] erodibility
    fractions: np.ndarray = field(default_factory=_empty_vec)  # per sediment


@dataclass
class CheckpointSettings:
    """[checkpoint]: the full state of the run written at the ends of chosen
    steps (model/checkpoint.py)"""
    every: int = 0  # every so many steps (0: not by count)
    times: np.ndarray = field(default_factory=lambda: np.zeros(0, REAL))
    keep_all: bool = False  # keep = "all": keep every checkpoint written

    def on(self) -> bool:
        return self.every > 0 or self.times.size > 0


@dataclass
class SequenceSettings:
    """[sequence]: shoreline trajectory and systems tracts (model/sequence.py)"""
    on: bool = False
    file: str = ''  # CSV of every step ("": none)
    still_move: REAL = REAL(-1)  # m; below: a still shoreline (-1: half a
    # cell side)
    # Dip sections and points (model/sections.py)
    sections: list = field(default_factory=list)  # (x0, y0, x1, y1), m
    points: list = field(default_factory=list)  # (x, y), m
    shelf_break_angle: REAL = REAL(0.025)  # degrees
    smoothing: REAL = REAL(1)  # cells (Gaussian sigma of a section)
    section_file: str = ''
    point_file: str = ''
    wheeler_file: str = ''


@dataclass
class StabilitySettings:
    """[stability]: increments and caps of the explicit schemes
    (model/stability.py)"""
    # 0: each scheme's own count. Above 0.25 it holds for slope dispersion
    # only, the one scheme that is stable there
    diffusion_number: REAL = REAL(0)
    cap_factor: REAL = REAL(1)  # on every cap of increments and passes
    stop: bool = False  # on_limit = "stop"


@dataclass
class FaciesClass:
    """A [[facies]] table: a class with rules (a rule not given holds)"""
    name: str = ''
    has_depth: bool = False
    depth_min: REAL = REAL(0)  # water_depth (m)
    depth_max: REAL = REAL(0)
    sediments: list = field(default_factory=list)  # grain classes, from 1
    has_fraction: bool = False
    fraction_min: REAL = REAL(0)  # fraction
    fraction_max: REAL = REAL(1)
    has_thickness: bool = False
    thickness_min: REAL = REAL(0)  # thickness (m)
    thickness_max: REAL = REAL(0)
    environments: list = field(default_factory=list)  # ENV_CLASS codes
    net: bool = False


@dataclass
class SeismicSection:
    """A [[seismic]] table: traces of a region of the grid to a SEG-Y file"""
    file: str = ''  # relative to the folder of the result
    has_x: bool = False
    has_y: bool = False
    x0: REAL = REAL(0)  # region (m from the grid origin)
    x1: REAL = REAL(0)
    y0: REAL = REAL(0)
    y1: REAL = REAL(0)
    every: REAL = REAL(1)  # every n-th node in both directions


@dataclass
class SyntheticWell:
    """A [[well]] table: a LAS log at the node nearest to (x, y)"""
    name: str = ''
    file: str = ''  # relative to the folder of the result; default name.las
    x: REAL = REAL(0)  # m from the grid origin
    y: REAL = REAL(0)


@dataclass
class SyntheticSettings:
    on: bool = False  # a [synthetic] table is given
    matrix_velocity: np.ndarray = field(default_factory=_empty_vec)  # m/s
    grain_density: np.ndarray = field(default_factory=_empty_vec)  # kg/m3
    porosity: np.ndarray = field(default_factory=_empty_vec)
    decay: np.ndarray = field(default_factory=_empty_vec)  # m
    fluid_velocity: REAL = REAL(1500)  # pore water and sea (m/s)
    fluid_density: REAL = REAL(1030)  # kg/m3
    basement_velocity: REAL = REAL(4500)
    basement_density: REAL = REAL(2600)
    replacement_velocity: REAL = REAL(2000)  # above sea level, to the datum
    has_datum: bool = False
    datum: REAL = REAL(0)  # elevation of time zero (m)
    frequency: REAL = REAL(30)  # peak frequency of the Ricker wavelet (Hz)
    sample_interval: REAL = REAL(2)  # ms
    length: REAL = REAL(0)  # trace length (ms; 0: to the deepest basement)
    well_step: REAL = REAL(0.5)  # depth step of the well logs (m)
    seismic: list = field(default_factory=list)
    wells: list = field(default_factory=list)


@dataclass
class TideSettings:
    range: REAL = REAL(0)  # tidal range (m); 0: off
    factor: REAL = REAL(0)  # erosion rate scale (m/ka)
    critical_velocity: np.ndarray = field(default_factory=_empty_vec)  # m/s
    period: REAL = REAL(12.42)  # h
    open_depth: REAL = REAL(10)  # sea at the edges below this depth (m)
    excursion: REAL = REAL(0)  # longest tidal excursion (m); 0: no limit
    time_curve: Curve = field(default_factory=Curve)


@dataclass
class PelagicSettings:
    rate: REAL = REAL(0)  # pelagic rain (m/ka)
    composition: np.ndarray = field(default_factory=_empty_vec)
    hemipelagic: REAL = REAL(0)  # extra rain at the shore (m/ka)
    hemipelagic_composition: np.ndarray = field(default_factory=_empty_vec)
    shore_length: REAL = REAL(20000)  # decay length (m)
    min_depth: REAL = REAL(0)  # no rain in shallower water (m)
    full_depth: REAL = REAL(100)  # full rain below (m)
    carbonate: np.ndarray = field(default_factory=_empty_vec)  # 1 = SED1
    lysocline: REAL = REAL(0)  # dissolution starts below (m; 0: ccd)
    ccd: REAL = REAL(0)  # no carbonate below (m); 0: no dissolution
    time_curve: Curve = field(default_factory=Curve)


@dataclass
class OrganicSettings:
    productivity: REAL = REAL(0)  # primary production (gC/m2/a)
    productivity_map: np.ndarray | None = None  # factor of it
    burial_max: REAL = REAL(0.6)  # oxic burial at fast deposition
    burial_rate: REAL = REAL(30)  # S (cm/ka) of half burial_max
    anoxic_efficiency: REAL = REAL(0.3)  # anoxic burial
    # S (cm/ka) of half of it, and S below which nothing is kept (ASSUMED)
    anoxic_rate: REAL = REAL(1)
    hardground_rate: REAL = REAL(0.2)
    omz_top: REAL = REAL(0)  # oxygen minimum zone (m); 0: none
    omz_bottom: REAL = REAL(0)
    stagnant_depth: REAL = REAL(0)  # m; 0: no stagnation
    dry_density: REAL = REAL(1600)  # of the deposit (kg/m3)
    time_curve: Curve = field(default_factory=Curve)


@dataclass
class ProvenanceSettings:
    """[provenance]: names of the sources of the sediment (same name: one
    source); the rest is filled by model.provenance.setup_provenance"""
    on: bool = False
    basement: str = 'basement'  # the basement and the initial deposits
    channel: list = field(default_factory=list)  # one per channel source,
    # all groups in file order (or one for all; default channel1, ...)
    growth: list = field(default_factory=list)  # one per [[growth]] group
    pelagic: str = 'pelagic'
    bedrock_unit: list = field(default_factory=list)  # one per unit
    # what the drift brings in as [wave_currents] <edge>_inflow says
    edge_inflow: str = 'edge_inflow'
    # Filled by setup_provenance
    sources: list = field(default_factory=list)  # source names (copy t)
    channel_source: list = field(default_factory=list)
    growth_source: list = field(default_factory=list)
    pelagic_source: int = 0
    edge_source: int = 0
    unit_source: list = field(default_factory=list)
    nclass: int = 0  # grain classes
    diameters: np.ndarray = field(default_factory=_empty_vec)  # of classes


@dataclass
class RunConfig:
    path: str = ''
    folder: str = ''  # relative paths start here ("" = current folder)
    title: str | None = None
    output: str = ''
    postprocess: str = ''
    exports: list[str] = field(default_factory=list)  # files to export to
    export_every: REAL = REAL(1)
    continue_from: str = ''
    grid: GridSettings = field(default_factory=GridSettings)
    bathymetry: np.ndarray | None = None
    bathymetry_file: str = ''
    bathymetry_z_factor: REAL = REAL(1.0)
    diameters: np.ndarray | None = None
    # one number for each sediment, or one (nx, ny) map for each
    base_fractions: np.ndarray | None = None
    # mixing layer of the bed under a flow (m; core/exchange.py). ASSUMED.
    # For the waves it is S_bio, the depth mixed by burrowing animals:
    # 9.8 +- 4.5 cm worldwide (Boudreau 1998)
    mixing_depth: REAL = REAL(0.1)
    # Mobility of the sizes in slope dispersion: (1 mm / diameter) to this
    # power (ASSUMED), or one value for each sediment
    mobility_exponent: REAL = REAL(0.3)
    mobility: np.ndarray | None = None
    mobility_where: str = ''  # File and line of it, for messages
    # k_s of each sediment for the waves (m); None: 2.5 x the diameter
    roughness: np.ndarray | None = None
    # Bare basement. false: "average" waves wear it at most at k V^2 (eq. 9
    # of processes/wave_power.py), slope dispersion not at all; true: it is
    # worn as fast as loose grains of its fractions would move (the rule
    # before the wear rate). ASSUMED
    loose_basement: bool = False
    # k of eq. 9 (m/ka per (m/s)^2); < 0: wave_power.ROCK_WEAR. ASSUMED
    rock_wear: REAL = REAL(-1)
    initial_tectonics: np.ndarray | None = None
    time: TimeSettings = field(default_factory=TimeSettings)
    dispersion: list[DispersionGroup] = field(default_factory=list)
    growth: list[GrowthGroup] = field(default_factory=list)
    channels: list[ChannelGroup] = field(default_factory=list)
    waves: list[WaveGroup] = field(default_factory=list)
    tectonics: list[TectonicsGroup] = field(default_factory=list)
    faults: list[FaultGroup] = field(default_factory=list)
    sheet_flow: list[SheetFlowGroup] = field(default_factory=list)
    # Muddy water of [[growth]] (stage 6), one value for the run: the
    # horizontal mixing D (m2/s; None: MUD_MIXING, ASSUMED) or the distance
    # L itself (m; None: from D)
    growth_mud_mixing: REAL | None = None
    growth_clarity_distance: REAL | None = None
    sheet_flow_sed_factor: REAL = REAL(0)
    sheet_flow_plume_length: REAL = REAL(2000)
    sheet_flow_manning: REAL = REAL(0.03)  # for the depth map (ASSUMED)
    tide: TideSettings = field(default_factory=TideSettings)
    structure: StructureSettings = field(default_factory=StructureSettings)
    flexure: FlexureSettings = field(default_factory=FlexureSettings)
    horizontal_motion: list = field(default_factory=list)
    thermal: ThermalSettings = field(default_factory=ThermalSettings)
    stream_power: StreamPowerSettings = field(
        default_factory=StreamPowerSettings)
    hillslope: HillslopeSettings = field(default_factory=HillslopeSettings)
    landform: LandformSettings = field(default_factory=LandformSettings)
    events: EventSettings = field(default_factory=EventSettings)
    environment: EnvironmentSettings = field(
        default_factory=EnvironmentSettings)
    platform: PlatformSettings = field(default_factory=PlatformSettings)
    slope_failure: SlopeFailureSettings = field(
        default_factory=SlopeFailureSettings)
    karst: KarstSettings = field(default_factory=KarstSettings)
    pelagic: PelagicSettings = field(default_factory=PelagicSettings)
    organic: OrganicSettings = field(default_factory=OrganicSettings)
    cementation: CementationSettings = field(
        default_factory=CementationSettings)
    salt: SaltSettings = field(default_factory=SaltSettings)
    backstrip: BackstripSettings = field(default_factory=BackstripSettings)
    bedrock: list[BedrockUnit] = field(default_factory=list)
    synthetic: SyntheticSettings = field(default_factory=SyntheticSettings)
    provenance: ProvenanceSettings = field(
        default_factory=ProvenanceSettings)
    facies: list[FaciesClass] = field(default_factory=list)  # file order
    checkpoint: CheckpointSettings = field(
        default_factory=CheckpointSettings)
    stability: StabilitySettings = field(default_factory=StabilitySettings)
    budget_file: str = ''  # [budget] file: grain-class budget per step
    sequence: SequenceSettings = field(default_factory=SequenceSettings)
    # Maps and fault traces imported from points and lines (for the log)
    import_notes: list[str] = field(default_factory=list)
    map_erosion: bool = False  # [maps] erosion: EROSION, EXHUMATION
    thrust_seq: ThrustSequenceSettings = field(
        default_factory=ThrustSequenceSettings)
    wave_currents: WaveCurrentSettings = field(
        default_factory=WaveCurrentSettings)
    wave_fronts: WaveFrontSettings = field(
        default_factory=WaveFrontSettings)
    # [[fuzzy_set]] name -> (variable, points); [[fuzzy_rule]] rows
    # (growth group index from 0, [(set, negated), ...], conclusion set)
    fuzzy_sets: dict = field(default_factory=dict)
    fuzzy_rules: list = field(default_factory=list)
    compaction: CompactionSettings = field(
        default_factory=CompactionSettings)
    testing: TestingSettings = field(default_factory=TestingSettings)

    def resolve(self, p: str) -> str:
        """A path of the run file, from the folder relative paths start at"""
        return resolve_path(p, self.folder)


def resolve_path(p: str, folder: str) -> str:
    """Path p relative to folder ("" = current folder), made absolute"""
    if not p or os.path.isabs(p):
        return p
    if not folder:
        return os.path.normpath(os.path.abspath(p))
    return os.path.join(folder, p)


# ------------------------------------------------------------------ reading

FAULT_TYPES = {'normal': 1, 'reverse': 2, 'dextral': 3, 'sinistral': 4,
               'rake': 5}
FAULT_TAPERS = {'elliptical': 1, 'bell': 2, 'none': 3}
FAULT_PROFILES = {'decay': 1, 'inclined_shear': 2, 'trishear': 3,
                  'elastic': 4, 'fault_bend': 5, 'detachment_fold': 6}
STRUCT_ORDERS = {'end': 0, 'start': 1}
SEQUENCE_RULES = {'slip': 1, 'taper': 2}

# Export formats (model/result_export.py)
EXPORT_EXTENSIONS = ('.pvd', '.vts', '.nc', '.grdecl', '.zmap', '.cps', '.csv',
                     '.xyz')
EXPORT_NAMES = '.pvd, .vts, .nc, .grdecl, .zmap, .cps, .csv or .xyz'

# Grid geometry keys and their defaults
_GEOM_DEFAULTS = {'cellside': '100', 'xorigin': '0', 'yorigin': '0',
                  'rotation': '0', 'nx': '', 'ny': ''}


def _copy(v: Value) -> Value:
    c = Value(v.kind, v.file, v.line)
    c.text = v.text
    c.items = list(v.items)
    c.fields = list(v.fields)
    c.table_array = v.table_array
    return c


def _float(text: str) -> REAL:
    return REAL(parse_prefix(text)[0])


def _whole_number(text: str) -> bool:
    n = parse_prefix(text)[1]
    return 0 < n == len(text)


class _Reader:
    def __init__(self, folder):
        self.folder = folder
        self.geom: dict[str, str] = {}  # geometry key -> number text
        self.geom_from: dict[str, str] = {}
        self.points_bathymetry = False  # bathymetry imported from points
        self.fit_origin = False  # its origin from the data
        self.notes: list[str] = []  # imported maps and traces (for the log)

    @staticmethod
    def fail(v, msg=None):
        if msg is None:
            raise InputError(v)
        raise InputError(v.where() + ': ' + msg)

    def path(self, p):
        if os.path.isabs(p) or not self.folder:
            return p
        return os.path.join(self.folder, p)

    def check_keys(self, tab, tname, known):
        for k, v in tab.fields:
            if k not in known:
                self.fail(v, f"unknown key '{k}'" +
                          ('' if not tname else f' in [{tname}]'))

    def merge_includes(self, tab):
        """Add the keys of the tables named by include (keys given in tab
        itself win)"""
        inc = tab.find('include')
        if inc is None:
            return
        if inc.is_string():
            files = [inc]
        elif inc.is_array():
            files = list(inc.items)
        else:
            self.fail(inc, 'include must be a file name or a list of names')
        tab.fields = [(k, v) for k, v in tab.fields if k != 'include']
        for f in files:
            if not f.is_string():
                self.fail(f, 'include must list file names')
            try:
                sub = toml.parse_file(self.path(f.text))
            except TomlError as e:
                self.fail(f, str(e))
            self.merge_includes(sub)
            for sk, sv in sub.fields:
                if tab.find(sk) is None:
                    tab.fields.append((sk, sv))

    def table(self, v, name, known):
        """A copy of table v with its includes merged and its keys checked"""
        if not v.is_table():
            self.fail(v, f'{name} must be a table [{name}]')
        t = _copy(v)
        self.merge_includes(t)
        self.check_keys(t, name, known)
        return t

    # Values

    def number_text(self, v, what) -> str:
        if not v.is_number():
            self.fail(v, f'{what} must be a number, not {v.kind_name()}')
        if not _whole_number(v.text):
            self.fail(v, f'{what}: {v.text} is not a number')
        return v.text

    def number(self, v, what) -> REAL:
        return _float(self.number_text(v, what))

    def string(self, v, what) -> str:
        if not v.is_string():
            self.fail(v, f'{what} must be a string')
        if '"' in v.text:
            self.fail(v, f"{what} must not contain '\"'")
        return v.text

    def vector(self, v, what) -> np.ndarray:
        if not v.is_array() or not v.items:
            self.fail(v, f'{what} must be an array of numbers')
        for x in v.items:
            if not x.is_number():
                self.fail(x, f'{what} must hold numbers only')
        return np.array([self.number(x, what) for x in v.items], REAL)

    def choice(self, v, what, names) -> int:
        if v.is_number():
            return int(self.number(v, what))
        if v.is_string() and v.text.lower() in names:
            return names[v.text.lower()]
        if v.is_string():
            self.fail(v, f'{what} must be one of: ' + ', '.join(names))
        self.fail(v, f'{what} must be a name or a number')

    def flag(self, v, what) -> bool:
        if not v.is_bool():
            self.fail(v, f'{what} must be true or false')
        return v.text == 'true'

    def single(self, v, name, keys):
        """One table [name], includes merged, keys checked"""
        if not v.is_table() or v.table_array:
            self.fail(v, f'{name} must be one table [{name}]')
        return self.table(v, name, keys)

    def rows(self, v, what) -> list[list[str]]:
        """Rows of number texts of [[...], ...] (or a single row [...])"""
        if not v.is_array() or not v.items:
            self.fail(v, what + ' must be an array of rows, e.g. '
                      '[[0, 1], [10, 2]]')
        rs = list(v.items) if v.items[0].is_array() else [v]
        out = []
        for r in rs:
            if not r.is_array() or not r.items:
                self.fail(r, what + ': every row must be an array of numbers')
            row = []
            for x in r.items:
                if not x.is_number():
                    self.fail(x, what + ': rows must hold numbers only')
                row.append(self.number_text(x, what))
            out.append(row)
        return out

    def rows_or_include(self, v, what):
        if v.is_table():
            inc = v.find('include')
            if inc is None or len(v.fields) != 1 or not inc.is_string():
                self.fail(v, what + ': use rows [[...], ...] or '
                          '{ include = "file.toml" }')
            try:
                sub = toml.parse_file(self.path(inc.text))
            except TomlError as e:
                self.fail(inc, str(e))
            if len(sub.fields) != 1 or not sub.fields[0][1].is_array():
                self.fail(inc, f"'{inc.text}' must hold exactly one key with "
                          'an array, e.g. curve = [[0, 1]]')
            return self.rows(sub.fields[0][1], f'{what} (from {inc.text})'), \
                inc
        return self.rows(v, what), v

    def matrix(self, v, what, min_cols):
        """(values per row, rows) array of a table of rows"""
        rows, at = self.rows_or_include(v, what)
        n = len(rows[0])
        if any(len(r) != n for r in rows):
            self.fail(at, what + ': all rows must have the same length')
        if n < min_cols:
            self.fail(at, f'{what}: rows must have {min_cols} or more '
                      'numbers')
        return np.array([[_float(t) for t in r] for r in rows], REAL).T.copy()

    def points(self, v, what):
        """The x and the y of [x, y] rows, and the value they stand at"""
        rows, at = self.rows_or_include(v, what)
        if any(len(r) != 2 for r in rows):
            self.fail(at, what + ': every row must hold 2 numbers [x, y]')
        return [_float(r[0]) for r in rows], [_float(r[1]) for r in rows], at

    def curve(self, v, what) -> Curve:
        """Curve of [x, y] rows, x never decreasing"""
        x, y, at = self.points(v, what)
        try:
            return Curve(x, y)
        except CurveError as e:
            self.fail(at, f'{what}: {e}')

    def mobility(self, v, what, cfg) -> np.ndarray:
        """Mobilities, one for each sediment: 0 or more"""
        m = self.vector(v, what)
        for x, y in zip(v.items, m):
            if not 0 <= y < np.inf:
                self.fail(x, f'{what} must hold finite numbers, 0 or more')
        n = None  # Not known here with continue_from
        if cfg.diameters is not None:
            n = len(cfg.diameters)
        elif cfg.base_fractions is not None:
            n = cfg.base_fractions.shape[-1]
        if n is not None and len(m) != n:
            self.fail(v, f'{what} has {len(m)} value(s); it needs one for '
                      f'each of the {n} sediments')
        return m

    # Maps

    def check_grid_header(self, g: GridFile, adopt: bool):
        """Header values of a grid file must agree with the grid geometry;
        with adopt, values the run does not give are taken from it"""
        for hk in sorted(g.header):
            hv = g.header[hk]
            k = hk.lower()
            if k in ('nx', 'ny'):
                continue
            if k in self.geom:
                have = self.geom[k]
                frm = self.geom_from.get(k, '')
            elif adopt:
                self.geom[k] = hv
                self.geom_from[k] = g.path
                continue
            else:
                have = _GEOM_DEFAULTS[k]
                frm = 'the default'
            if not same_real(have, hv):
                self.fail(f'{g.path}: {hk} = {hv} differs from {hk} = {have}'
                          f' ({frm})')
        for k in ('nx', 'ny'):
            n = g.nx if k == 'nx' else g.ny
            if k in self.geom:
                if parse_int(self.geom[k]) != n:
                    self.fail(f'{g.path}: the grid has {k.upper()} = {n}, the '
                              f'model has {k.upper()} = {self.geom[k]} '
                              f'({self.geom_from.get(k, "")})')
            elif adopt:
                self.geom[k] = str(n)
                self.geom_from[k] = g.path

    def grid_values(self, v, what, adopt) -> np.ndarray:
        """Values of a map (a .grid file or { values = [[...]] })"""
        if v.is_string():
            try:
                g = read_grid_file(self.path(v.text))
            except InputError as e:
                self.fail(v, str(e))
            g.path = v.text
        elif v.is_table() and v.find('values') is not None and \
                len(v.fields) == 1:
            vals = v.find('values')
            rows = self.rows(vals, what)
            if any(len(r) != len(rows[0]) for r in rows):
                self.fail(vals, what + ': all rows must have the same length')
            g = GridFile(v.where(), values=np.array(
                [[_float(t) for t in r] for r in rows]).T)
        else:
            self.fail(v, what + ' must be a .grid file name, '
                      '{ values = [[...], ...] } (rows south to north) or '
                      'points in world coordinates ("points.xyz" or '
                      '{ file = ..., z_factor = ... })')
        self.check_grid_header(g, adopt)
        return g.values.astype(REAL)

    def map(self, v, what, adopt=False) -> np.ndarray:
        """A map: "file.grid", { values = [[...], ...] }, or points in world
        coordinates: "points.xyz" (X Y Z, CSV, IRAP) or { file = "...",
        z_factor = -1 }"""
        if v.is_string() and not is_grid_path(v.text):
            return self.import_map(v, v.text, 1.0, what)
        if v.is_table() and v.find('file') is not None:
            f = v.find('file')
            zf = 1.0
            self.check_keys(v, what, {'file', 'z_factor'})
            if not f.is_string():
                self.fail(v, what + ' must be { file = "points.xyz", '
                          'z_factor = ... }')
            z = v.find('z_factor')
            if z is not None:
                zf = float(self.number(z, 'z_factor'))
            if is_grid_path(f.text):
                self.fail(f, what + ': a .grid map is given as "file.grid"; '
                          '{ file = ... } is for points')
            return self.import_map(f, f.text, zf, what)
        return self.grid_values(v, what, adopt)

    # Points and lines in world coordinates

    def placed_grid(self, v, what, needsize) -> GridGeometry:
        """The model grid in world coordinates, for points and lines read
        from interpretation files; with needsize also its number of
        nodes"""
        size = 'nx' in self.geom and 'ny' in self.geom
        if self.points_bathymetry and (self.fit_origin or
                                       (needsize and not size)):
            self.fail(v, what + ': points and lines from a file need the '
                      'grid placed first; the bathymetry is imported from '
                      'points, so give xorigin, yorigin, nx and ny in [grid]')
        if needsize and not size:
            self.fail(v, what + ': points from a file need nx and ny (in '
                      '[grid] or from a .grid bathymetry)')

        def num(k, d):
            return float(_float(self.geom[k])) if k in self.geom else d
        g = GridGeometry()
        g.cellside = num('cellside', 100.0)
        g.xorigin = num('xorigin', 0.0)
        g.yorigin = num('yorigin', 0.0)
        g.rotation = num('rotation', 0.0)
        g.nx = int(num('nx', 0)) if size else 0
        g.ny = int(num('ny', 0)) if size else 0
        return g

    def import_map(self, v, file, zfactor, what) -> np.ndarray:
        """A map from scattered points or an IRAP grid in world
        coordinates, resampled on the model grid"""
        g = self.placed_grid(v, what, True)
        log = io.StringIO()
        pts = read_surface_points(self.path(file), zfactor, log)
        grid = None
        if pts is not None:
            grid = regrid_surface(*pts, g, log)
        if grid is None:
            last = ''
            for line in log.getvalue().split('\n'):
                if 'ERROR' in line:
                    last = line
            self.fail(v, what + ': ' + (last if last else
                                        f"cannot import '{file}'"))
        self.notes.append(f"{what} map from '{file}' ({len(pts[0])} points)")
        for line in log.getvalue().split('\n'):
            if 'WARNING' in line:
                self.notes.append(f'  {what}: {line}')
        return grid

    def trace(self, v) -> np.ndarray:
        """A fault trace: rows [x, y] (m, model coordinates) or a line of an
        interpretation file in world coordinates: { file = "faults.csv",
        name = "F1" } (name: the line's name or number; not needed when the
        file holds one line)"""
        if not v.is_table():
            x, y, _ = self.points(v, 'trace')
            line = np.zeros(len(x), COMPLEX)
            line.real = x
            line.imag = y
            return line
        f = v.find('file')
        self.check_keys(v, 'trace', {'file', 'name'})
        if f is None or not f.is_string():
            self.fail(v, 'trace must be rows [x, y] (m, model coordinates) '
                      'or { file = "faults.csv", name = "F1" } (world '
                      'coordinates)')
        g = self.placed_grid(v, 'trace', False)
        try:
            lines = read_polylines(self.path(f.text))
        except ValueError as e:
            self.fail(f, str(e))
        names = ', '.join(f'"{p.name}"' for p in lines[:20])
        p = None
        n = v.find('name')
        if n is not None:
            want = n.text
            for line in lines:
                if line.name == want:
                    p = line
                    break
            if p is None and n.is_number():
                m = re.match(r'[ \t\n\v\f\r]*[+-]?\d+', want)  # atoi
                k = int(m.group(0)) if m else 0
                if 1 <= k <= len(lines):
                    p = lines[k - 1]
            if p is None:
                self.fail(n, f"'{f.text}' has no line '{want}' (it has "
                          f'{names})')
        elif len(lines) == 1:
            p = lines[0]
        else:
            self.fail(v, f"'{f.text}' holds {len(lines)} lines: give name "
                      f'({names})')
        if len(p.x) < 2:
            self.fail(v, f"line '{p.name}' of '{f.text}' has fewer than 2 "
                      'points')
        cur = np.zeros(len(p.x), COMPLEX)
        cs = g.cellside
        for i in range(len(p.x)):
            gx, gy = g.grid_xy(p.x[i], p.y[i])
            cur[i] = complex(REAL(gx * cs), REAL(gy * cs))
        self.notes.append(f"fault trace '{p.name}' from '{f.text}' "
                          f'({len(p.x)} points)')
        return cur


OLD_DISPERSION_FACTOR = 10000  # m2/ka of diffusivity for a factor of 1


# Process groups: TOML table name, settings class, keys (the first one is
# required)
def _group_keys(r: _Reader, gname, t, g, cfg):
    """Read the keys of process group table t into the group settings g"""
    num = r.number
    for k, v in t.fields:
        if k in ('factor', 'sed_factor', 'diffusivity', 'sed_id',
                 'event_period', 'event_duration', 'drag',
                 'spreading_angle', 'source_width', 'source_thickness',
                 'mud_critical_stress', 'mud_erosion_rate',
                 'fresh_mud_stress', 'fresh_mud_rate',
                 'flood_share', 'mud_with_sand', 'avulsion_depths',
                 'mouth_bar_widths', 'flood_mud_length',
                 'flood_mud_far_share',
                 'bank_migration', 'old_bank_speed', 'mud_bank_speed', 'rake',
                 'dip', 'hw_side', 'strike', 'hw_decay', 'fw_decay',
                 'fw_ratio', 'link_to',
                 'link_threshold', 'lateral_decay', 'detachment_depth',
                 'shear_angle', 'tip_depth', 'trishear_angle', 'propagation',
                 'bottom_depth', 'flat_depth', 'fold_width', 'wave_base',
                 'wave_erosion_rate', 'shoreface_length', 'surface_light',
                 'saturating_light', 'light_extinction', 'bed_speed_slope'):
            setattr(g, k, num(v, k))
        elif k in ('full_width', 'avulsion_above_plain', 'belt_to_depth',
                   'mud_plugs',
                   'bank_height'):
            setattr(g, k, r.flag(v, f'[{gname}] {k}'))
        elif k == 'mobility':
            g.mobility = r.mobility(v, '[dispersion] mobility', cfg)
            g.mobility_where = v.where()
        elif k == 'lateral':
            g.lateral = r.flag(v, k)
        elif k == 'profile':
            g.profile = r.choice(v, k, FAULT_PROFILES)
        elif k.endswith('_curve'):
            setattr(g, k, r.curve(v, k))
        elif k == 'map':
            g.map = r.map(v, k)
        elif k == 'sources':
            g.sources = r.matrix(v, k, 3)
        elif k == 'trace':
            g.trace = r.trace(v)
        elif k == 'type':
            g.type = r.choice(v, k, FAULT_TYPES)
        elif k == 'taper':
            g.taper = r.choice(v, k, FAULT_TAPERS)
        elif k == 'factory':
            g.factory = r.string(v, k)
            if g.factory and g.factory not in GROWTH_FACTORIES:
                r.fail(v, 'factory must be "tropical", "cool_water" or '
                       '"mud_mound"')


def _check_wave(r: _Reader, t, g: WaveGroup):
    """Values of wave group g that waves cannot have"""
    if not 0 <= g.factor < np.inf:
        r.fail(t.find('factor'), '[wave] factor must be a finite number, 0 '
               'or more')
    v = t.find('sed_factor')
    if v is not None and not 0 <= g.sed_factor < np.inf:
        r.fail(v, '[wave] sed_factor must be a finite number, 0 or more')
    s = np.asarray(g.sources)
    if not s.size and g.factor > 0:
        r.fail(t, '[wave] needs sources')
    if s.size:
        v = t.find('sources')
        if not np.isfinite(s).all():
            r.fail(v, '[wave] sources must hold finite numbers')
        if (s[1] < 0).any():
            r.fail(v, '[wave] sources: the amplitude must be 0 or more')
        if (s[2] <= 0).any():
            r.fail(v, '[wave] sources: the period must be above 0')


def _check_dispersion(r: _Reader, t, g: DispersionGroup):
    """The diffusivity of group g, from the old key factor too, and values
    that diffusion cannot have"""
    for k in ('diffusivity', 'factor'):
        v = t.find(k)
        if v is not None and not 0 <= getattr(g, k) < np.inf:
            r.fail(v, f'[dispersion] {k} must be a finite number, 0 or more')
    if g.factor is not None:
        g.diffusivity = REAL(OLD_DISPERSION_FACTOR * float(g.factor))
    for k in ('level_curve', 'time_curve'):
        y = getattr(g, k).y
        if len(y) and not (np.isfinite(y).all() and (y >= 0).all()):
            r.fail(t.find(k), f'[dispersion] {k} multiplies the diffusivity: '
                   'its values must be finite and 0 or more')
    if g.map is not None and not (np.isfinite(g.map).all() and
                                  (g.map >= 0).all()):
        r.fail(t.find('map'), '[dispersion] map multiplies the diffusivity: '
               'its values must be finite and 0 or more')


_TURBIDITY_KEYS = ('drag', 'spreading_angle', 'source_width',
                   'source_thickness', 'mud_critical_stress',
                   'mud_erosion_rate', 'fresh_mud_stress',
                   'fresh_mud_rate')


def _check_turbidity(r: _Reader, t, g, bad):
    """The keys and source rows of turbidity currents (stage 5b)"""
    for k, v in (('event_period', g.event_period),
                 ('event_duration', g.event_duration)):
        if not (np.isfinite(v) and v > 0):
            r.fail(t.find(k) or t, f'[channel] {k} of turbidity currents '
                   'must be above 0 (give event_period and event_duration)')
    if not (np.isfinite(g.factor) and g.factor >= 0):
        bad('factor', 'must be 0 or more')
    if not 0.001 <= g.drag <= 0.03:
        bad('drag', 'is the bed friction c_D*: from 0.001 to 0.03')
    if not 0 <= g.spreading_angle <= 45:
        bad('spreading_angle', 'must be 0 to 45 degrees')
    if not 0 < g.mud_critical_stress <= 100:
        bad('mud_critical_stress', 'is the stress at which mud starts to '
            'erode: above 0, at most 100 (Pa)')
    if not 0 <= g.mud_erosion_rate <= 0.1:
        bad('mud_erosion_rate', 'must be 0 to 0.1 (kg m-2 s-1)')
    if not 0 <= g.fresh_mud_stress <= 100:
        bad('fresh_mud_stress', 'is the stress above which the current takes '
            'up again the mud it has just laid: 0 to 100 (Pa)')
    if not 0 <= g.fresh_mud_rate <= 100:
        bad('fresh_mud_rate', 'must be 0 to 100 (kg N-1 s-1)')
    for k in ('source_width', 'source_thickness'):
        if k in g.given and not (np.isfinite(getattr(g, k)) and
                                 getattr(g, k) > 0):
            bad(k, 'must be above 0 (m)')
    s = np.asarray(g.sources, np.float64)
    if not s.size:
        r.fail(t, '[channel] turbidity currents need sources')
    g.where = t.find('sources').where()
    if s.ndim != 2 or s.shape[0] < 4:
        bad('sources', 'rows are x, y, water discharge and the discharge of '
            'each sediment')
    for j in range(s.shape[1]):
        water, sediment = s[2, j], s[3:, j]
        if not (np.isfinite(s[:, j]).all() and water > 0 and
                (sediment >= 0).all() and sediment.sum() > 0):
            bad('sources', f'row {j + 1}: the water discharge must be above '
                '0, the sediment discharges 0 or more and not all 0 (m3/s)')
        share = sediment.sum() / (water + sediment.sum())
        if share > 0.3:
            bad('sources', f'row {j + 1}: sediment is {share:.3g} of the '
                'volume; a turbidity current has at most 0.3')


def _check_channel(r: _Reader, t, g):
    """The keys of rivers (stage 5) and turbidity currents (stage 5b)"""
    def bad(k, text):
        r.fail(t.find(k), f'[channel] {k} {text}')
    if 'event_period' in g.given or 'event_duration' in g.given:
        if g.event_period != 0 or g.event_duration != 0:
            _check_turbidity(r, t, g, bad)
    else:
        for k in _TURBIDITY_KEYS:
            if k in g.given:
                bad(k, 'is for turbidity currents (with event_period and '
                    'event_duration)')
    if 'flood_share' in g.given and not 0 < g.flood_share <= 1:
        bad('flood_share', 'is the load of the mean year over that of a year '
            'all in flood: above 0 and at most 1')
    if not (np.isfinite(g.mud_with_sand) and g.mud_with_sand >= 0):
        bad('mud_with_sand', 'must be 0 or more')
    if not (np.isfinite(g.avulsion_depths) and g.avulsion_depths > 0):
        bad('avulsion_depths', 'must be above 0')
    if not (np.isfinite(g.mouth_bar_widths) and g.mouth_bar_widths > 0):
        bad('mouth_bar_widths', 'must be above 0')
    if not (np.isfinite(g.bank_migration) and g.bank_migration >= 0):
        bad('bank_migration', 'must be 0 or more (share of the width per '
            'year)')
    if not 0 < g.old_bank_speed <= 1:
        bad('old_bank_speed', 'must be above 0 and at most 1')
    if 'bank_height' in g.given and not g.bank_migration > 0:
        bad('bank_height', 'is for rivers with bends (bank_migration)')
    if g.mud_plugs and not (g.bank_migration > 0 and g.belt_to_depth):
        bad('mud_plugs', 'is for rivers with bends that lay their belt down '
            'to their depth (bank_migration and belt_to_depth)')
    if 'mud_bank_speed' in g.given:
        if not 0 < g.mud_bank_speed <= 1:
            bad('mud_bank_speed', 'must be above 0 and at most 1')
        if not g.bank_migration > 0:
            bad('mud_bank_speed', 'is for rivers with bends (bank_migration)')
        if g.mud_bank_speed < 1 and g.old_bank_speed < 1:
            bad('mud_bank_speed', 'and old_bank_speed below 1 both slow the '
                'river outside its belt: give one of them')
    if not (np.isfinite(g.flood_mud_length) and g.flood_mud_length >= 0):
        bad('flood_mud_length', 'must be 0 or more (m)')
    if not 0 <= g.flood_mud_far_share <= 1:
        bad('flood_mud_far_share', 'must be from 0 to 1')
    if g.flood_mud_length > 0 and 'flood_mud_far_share' not in g.given:
        bad('flood_mud_length', 'needs flood_mud_far_share, the share of the '
            'rise far from the river (0 to 1); it has no default')
    if 'flood_mud_far_share' in g.given and 'flood_mud_length' not in g.given:
        bad('flood_mud_far_share', 'needs flood_mud_length (m)')


_GROUPS = [
    # TOML name, RunConfig attribute, class, known keys
    ('dispersion', 'dispersion', DispersionGroup,
     ['diffusivity', 'factor', 'mobility', 'level_curve', 'time_curve',
      'map', 'wave_base',
      'wave_erosion_rate', 'shoreface_length']),
    ('growth', 'growth', GrowthGroup,
     ['factor', 'sed_id', 'level_curve', 'time_curve', 'energy_curve',
      'clarity_curve', 'bed_speed_curve', 'bed_speed_slope', 'map',
      'factory', 'surface_light',
      'saturating_light', 'light_extinction', 'clarity_distance',
      'mud_mixing']),
    ('channel', 'channels', ChannelGroup,
     ['factor', 'event_period', 'event_duration', 'sources', 'time_curve',
      'drag', 'spreading_angle', 'source_width', 'source_thickness',
      'mud_critical_stress', 'mud_erosion_rate', 'fresh_mud_stress',
      'fresh_mud_rate', 'flood_share', 'mud_with_sand', 'avulsion_depths',
      'bank_migration', 'mouth_bar_widths', 'old_bank_speed',
      'full_width', 'avulsion_above_plain',
      'belt_to_depth', 'bank_height', 'mud_bank_speed', 'mud_plugs',
      'flood_mud_length', 'flood_mud_far_share']),
    ('wave', 'waves', WaveGroup,
     ['factor', 'sed_factor', 'sources', 'time_curve']),
    ('tectonics', 'tectonics', TectonicsGroup,
     ['factor', 'map', 'time_curve']),
    ('fault', 'faults', FaultGroup,
     ['factor', 'type', 'rake', 'dip', 'hw_side', 'strike', 'hw_decay',
      'fw_decay', 'fw_ratio', 'link_to', 'link_threshold',
      'lateral_decay', 'detachment_depth', 'shear_angle', 'tip_depth',
      'trishear_angle', 'propagation', 'bottom_depth', 'flat_depth',
      'fold_width', 'taper', 'profile', 'lateral', 'trace',
      'time_curve']),
    ('sheet_flow', 'sheet_flow', SheetFlowGroup,
     ['factor', 'sed_factor', 'plume_length', 'manning', 'time_curve',
      'map']),
]


def _check_growth_keys(r: _Reader, t, g: GrowthGroup, cfg: RunConfig, once):
    """The light law and the muddy-water keys of a [[growth]] group (stage
    6). mud_mixing and clarity_distance are one value for the run."""
    for k in ('mud_mixing', 'clarity_distance'):
        y = t.find(k)
        if y is None:
            continue
        x = r.number(y, k)
        if k in once:
            if x != r.number(once[k], k):
                r.fail(y, f'{k} of [[growth]] is one value for all groups; '
                       f'{once[k].where()} gives another')
            continue
        once[k] = y
        if not (np.isfinite(x) and (x > 0 if k == 'mud_mixing' else x >= 0)):
            r.fail(y, f'[growth] {k} must be ' + (
                'above 0 (m2/s)' if k == 'mud_mixing' else
                '0 (no spreading) or more (m)'))
        setattr(cfg, 'growth_' + k, x)
    if 'mud_mixing' in once and 'clarity_distance' in once:
        r.fail(once['clarity_distance'], '[growth] clarity_distance sets the '
               'distance L itself: give it or mud_mixing, not both')
    x = t.find('bed_speed_slope')
    if x is not None:
        if t.find('bed_speed_curve') is None:
            r.fail(x, '[growth] bed_speed_slope needs bed_speed_curve')
        if not 0 < g.bed_speed_slope < 90:
            r.fail(x, '[growth] bed_speed_slope must be above 0 and below 90 '
                   '(degrees)')
    two = (g.surface_light is None, g.saturating_light is None)
    if two[0] != two[1]:
        r.fail(t, '[growth] surface_light and saturating_light: give both or '
               'neither')
    if not two[0] and g.light_extinction is None:
        r.fail(t, '[growth] surface_light and saturating_light need '
               'light_extinction (k, 1/m)')
    if two[0] and g.light_extinction is not None:
        r.fail(t.find('light_extinction'), '[growth] light_extinction needs '
               'surface_light and saturating_light')
    if not two[0]:
        for k in ('surface_light', 'saturating_light', 'light_extinction'):
            x = getattr(g, k)
            if not (np.isfinite(x) and x > 0):
                r.fail(t.find(k), f'[growth] {k} must be above 0')
        if t.find('level_curve') is not None:
            r.fail(t.find('level_curve'), '[growth] the light keys give the '
                   'law of depth (eq. 1): give them or level_curve, not both')


def _read_groups(r: _Reader, root: Value, cfg: RunConfig):
    for gname, attr, cls, keys in _GROUPS:
        if gname == 'fault':  # [[bedrock_unit]] comes before the faults
            _read_bedrock_units(r, root, cfg)
        v = root.find(gname)
        if v is None:
            continue
        if v.is_table():
            tabs = [v]
        elif v.is_array() and v.table_array:
            tabs = list(v.items)
        else:
            r.fail(v, f'{gname} must be a table [{gname}] or tables '
                   f'[[{gname}]]')
        once = {}
        groups = getattr(cfg, attr)
        tabs = [r.table(t, gname, set(keys)) for t in tabs]
        for t in tabs:
            if gname == 'dispersion':
                old = t.find('factor')
                if old is None and t.find('diffusivity') is None:
                    r.fail(t, '[dispersion] needs diffusivity (m2/ka)')
                if old is not None and t.find('diffusivity') is not None:
                    r.fail(old, '[dispersion] has both diffusivity and '
                           'factor, its old key (diffusivity = '
                           f'{OLD_DISPERSION_FACTOR} x factor); give '
                           'diffusivity only')
            elif t.find(keys[0]) is None:
                r.fail(t, f'[{gname}] needs {keys[0]}')
        for t in tabs:
            if gname == 'sheet_flow':
                # these keys: one value for all groups
                for k in ('sed_factor', 'plume_length', 'manning'):
                    y = t.find(k)
                    if y is None:
                        continue
                    if k in once:
                        r.fail(y, f'{k} of [[sheet_flow]] is one value for '
                               'all groups; it is already given at '
                               f'{once[k].where()}')
                    once[k] = y
                    x = r.number(y, k)
                    if k == 'manning' and not 0 < x < 1:
                        r.fail(y, '[sheet_flow] manning must be above 0 and '
                               'below 1 (s m^-1/3)')
                    setattr(cfg, 'sheet_flow_' + k, x)
                if t.find('map') is None:
                    r.fail(t, '[sheet_flow] needs map (the sources)')
            g = cls()
            ordered = Value(TABLE)
            ordered.fields = [(k, t.find(k)) for k in keys
                              if t.find(k) is not None and
                              (gname != 'sheet_flow' or
                               k in ('factor', 'map', 'time_curve'))]
            _group_keys(r, gname, ordered, g, cfg)
            if gname == 'dispersion':
                _check_dispersion(r, t, g)
            if gname == 'growth':
                _check_growth_keys(r, t, g, cfg, once)
            if gname == 'growth' and g.factory:
                growth_factory(g)
            if gname == 'wave':
                _check_wave(r, t, g)
            if gname == 'channel':
                g.given = tuple(k for k, _ in ordered.fields)
                _check_channel(r, t, g)
            groups.append(g)


def _read_bathymetry(r: _Reader, root: Value, cfg: RunConfig):
    v = root.find('bathymetry')
    if v is None:
        return
    b = r.table(v, 'bathymetry', {'file', 'values', 'plane', 'z_factor'})
    if sum(b.find(k) is not None for k in ('file', 'values', 'plane')) != 1:
        r.fail(b, '[bathymetry] needs exactly one of file, values, plane')
    v = b.find('z_factor')
    if v is not None:
        cfg.bathymetry_z_factor = r.number(v, 'z_factor')
        if b.find('file') is None or is_grid_path(b.find('file').text):
            r.fail(v, 'z_factor applies to imported X Y Z, .evg or IRAP '
                   'files only')
    if b.find('file') is not None:
        v = b.find('file')
        if not v.is_string():
            r.fail(v, 'file must be a file name')
        if is_grid_path(v.text):
            cfg.bathymetry = r.map(v, 'bathymetry', adopt=True)
        else:
            cfg.bathymetry_file = r.string(v, 'file')
            r.points_bathymetry = True
            r.fit_origin = 'xorigin' not in r.geom and 'yorigin' not in r.geom
    elif b.find('values') is not None:
        v = b.find('values')
        t = Value(TABLE, v.file, v.line)
        t.fields.append(('values', v))
        cfg.bathymetry = r.map(t, 'bathymetry values', adopt=True)
    else:
        p = b.find('plane')
        usage = ('plane must be { z0 = ..., slope_x = ..., slope_y = ... } '
                 '(m, m/m along the grid axes)')
        if not p.is_table():
            r.fail(p, usage)
        r.check_keys(p, 'bathymetry plane', {'z0', 'slope_x', 'slope_y'})
        if p.find('z0') is None:
            r.fail(p, usage)
        for k in ('nx', 'ny', 'cellside'):
            if k not in r.geom:
                r.fail(p, f'plane needs {k} in [grid]')
        z0 = parse_prefix(r.number_text(p.find('z0'), 'z0'))[0]
        sx = sy = 0.0
        if p.find('slope_x') is not None:
            sx = parse_prefix(r.number_text(p.find('slope_x'), 'slope_x'))[0]
        if p.find('slope_y') is not None:
            sy = parse_prefix(r.number_text(p.find('slope_y'), 'slope_y'))[0]
        cs = parse_prefix(r.geom['cellside'])[0]
        nx = parse_int(r.geom['nx'])
        ny = parse_int(r.geom['ny'])
        if nx < 1 or ny < 1:
            r.fail(p, 'plane needs nx and ny of 1 or more')
        # Values rounded to 9 significant digits, as a map file holds them
        cfg.bathymetry = np.array(
            [[_float('%.9g' % (z0 + sx * ix * cs + sy * iy * cs))
              for iy in range(ny)] for ix in range(nx)], REAL)


def _trim(s: str) -> str:
    return s.strip(' \t\r')


def apply_setting(root: Value, setting: str):
    """Change one value of a TOML table: setting is "path=value", the path a
    key with its tables and array elements, e.g. "output", "tide.range",
    "dispersion[1].factor", "time.sealevel_curve[2][2]" (elements counted
    from 1), the value TOML ("0.5", "'out/r.gridb'", "[1, 2]"). The key may
    be new in an existing table; the tables and elements on the way must
    exist. Raises InputError."""
    eq = setting.find('=')
    path = _trim(setting[:eq]) if eq >= 0 else _trim(setting)
    if eq < 0 or not path:
        raise InputError(f"setting '{setting}' is not path=value")
    where = f"setting '{setting}'"
    try:
        parsed = toml.parse_text('v = ' + setting[eq + 1:], where)
    except TomlError as e:
        raise InputError(str(e))
    if len(parsed.fields) != 1:
        raise InputError(where + ': not one TOML value')
    value = parsed.fields[0][1]
    cur = root
    pos = 0
    while True:
        end = path.find('.', pos)
        part = path[pos:] if end < 0 else path[pos:end]
        br = part.find('[')
        name = _trim(part if br < 0 else part[:br])
        if not name or not cur.is_table():
            raise InputError(f"{where}: '{path[:pos + len(part)]}' does not "
                             'name a key of a table')
        last = end < 0
        nxt = cur.find(name)
        if nxt is None:
            if not last or br >= 0:
                raise InputError(f"{where}: no '{name}' in the run file")
            nxt = Value()
            cur.fields.append((name, nxt))
        while br >= 0:
            cl = part.find(']', br)
            num = '' if cl < 0 else part[br + 1:cl]
            k = int(num) if num.isdigit() or (num[:1] in '+-' and
                                                num[1:].isdigit()) else None
            if k is None or k < 1 or not nxt.is_array() or \
                    k > len(nxt.items):
                there = (f'{len(nxt.items)} there, counted from 1'
                         if nxt.is_array() else 'not an array')
                raise InputError(f"{where}: '{part if cl < 0 else part[:cl + 1]}"
                                 f"': no element [{num}] ({there})")
            nxt = nxt.items[k - 1]
            br = part.find('[', cl)
        if last:
            value.file = where
            value.line = 1
            # Replace in place: the parent holds this object
            for a in Value.__slots__:
                setattr(nxt, a, getattr(value, a))
            return
        cur = nxt
        pos = end + 1


def _canonical(v: Value, out: list):
    out.append(chr(ord('0') + v.kind) + v.text + '\x1f')
    if v.is_array():
        out.append(f'{len(v.items)}' + ('T' if v.table_array else 'A'))
        for e in v.items:
            _canonical(e, out)
    if v.is_table():
        out.append(f'{len(v.fields)}{{')
        for k, e in v.fields:
            out.append(k + '=')
            _canonical(e, out)
    out.append('\x1e')


def run_fingerprint(path: str, settings=()) -> int:
    """Hash of a run file as read, with settings ("key=value") applied,
    without [checkpoint], output and [time] step_count: the part of a run a
    restart must share with the run that wrote the checkpoint (files the run
    file includes or reads are checked by the initial state). Raises
    InputError."""
    import hashlib
    try:
        root = toml.parse_file(path)
    except TomlError as e:
        raise InputError(str(e))
    for setting in settings:
        apply_setting(root, setting)
    root.fields = [f for f in root.fields
                   if f[0] not in ('checkpoint', 'output')]
    time = root.find('time')
    if time is not None and time.is_table():
        time.fields = [f for f in time.fields if f[0] != 'step_count']
    out = []
    _canonical(root, out)
    h = hashlib.blake2b(''.join(out).encode('utf-8', 'surrogateescape'),
                        digest_size=8)
    return int.from_bytes(h.digest(), 'little')


def read_run(path: str, folder: str = '', settings=()) -> RunConfig:
    """Read and check a run file; each of settings ("key=value", see
    apply_setting) changes it as read, before it is checked. Raises
    InputError."""
    try:
        root = toml.parse_file(path)
    except TomlError as e:
        raise InputError(str(e))
    for setting in settings:
        apply_setting(root, setting)
    try:
        return _read_run(root, path, folder)
    except TomlError as e:
        raise InputError(str(e))


def _read_run(root: Value, path: str, folder: str) -> RunConfig:
    r = _Reader(folder)
    cfg = RunConfig(path=path, folder=folder)
    r.merge_includes(root)
    known = {'title', 'output', 'postprocess', 'export', 'export_every',
             'continue_from', 'grid', 'bathymetry', 'sediments', 'time',
             'initial_tectonics', 'structure', 'flexure', 'thermal',
             'stream_power', 'hillslope', 'slope_failure', 'karst',
             'cementation', 'pelagic', 'organic', 'salt', 'backstrip',
             'bedrock_unit', 'maps', 'thrust_sequence', 'synthetic',
             'seismic', 'well', 'provenance', 'wave_currents',
             'wave_fronts', 'fuzzy_set', 'fuzzy_rule',
             'compaction', 'tide', 'facies', 'checkpoint',
             'stability', 'budget', 'sequence', 'horizontal_motion',
             'landformDynamics',
             'highEnergyEvents', 'paleoEnvironment', 'carbonatePlatform',
             'testing'}
    known.update(g[0] for g in _GROUPS)
    r.check_keys(root, '', known)

    for key in ('title', 'output', 'postprocess'):
        v = root.find(key)
        if v is not None:
            setattr(cfg, key, r.string(v, key))

    # Export of the result: "file" or ["file", ...] (model/result_export.py)
    v = root.find('export')
    if v is not None:
        if v.is_string():
            names = [v]
        elif v.is_array() and v.items:
            names = list(v.items)
        else:
            r.fail(v, 'export must be a file name or an array of file names '
                   f'({EXPORT_NAMES})')
        for x in names:
            if not x.is_string():
                r.fail(x, 'export must hold file names (strings)')
            if os.path.splitext(x.text)[1].lower() not in EXPORT_EXTENSIONS:
                r.fail(x, f"export file '{x.text}' must end in "
                       f'{EXPORT_NAMES}')
            cfg.exports.append(x.text)
    v = root.find('export_every')
    if v is not None:
        cfg.export_every = r.number(v, 'export_every')

    cont = root.find('continue_from')
    if cont is not None:
        if not cont.is_string():
            r.fail(cont, 'continue_from must be the name of a SedArch '
                   'result file (.grid or .gridb)')
        for t in ('grid', 'bathymetry'):
            if root.find(t) is not None:
                r.fail(root.find(t), f'[{t}] is taken from the continue_from '
                       'file; remove it')
        if root.find('initial_tectonics') is not None:
            r.fail(root.find('initial_tectonics'), 'initial_tectonics is '
                   'taken from the continue_from file; remove it')
        cfg.continue_from = cont.text

    # Sediments
    sed = Value(TABLE)
    v = root.find('sediments')
    if v is not None:
        sed = r.table(v, 'sediments', {'diameters', 'base_fractions',
                                       'mixing_depth', 'mobility_exponent',
                                       'mobility', 'roughness',
                                       'loose_basement', 'rock_wear'})
        for k in ('diameters', 'base_fractions'):
            if cfg.continue_from and sed.find(k) is not None:
                r.fail(sed.find(k), f'{k} is taken from the continue_from '
                       'file; remove it')
        v = sed.find('mixing_depth')
        if v is not None:
            cfg.mixing_depth = r.number(v, 'mixing_depth')
            if not MIN_MIXING_DEPTH <= cfg.mixing_depth < np.inf:
                r.fail(v, 'mixing_depth must be at least '
                       f'{MIN_MIXING_DEPTH:g} m')
        v = sed.find('diameters')
        if v is not None:
            cfg.diameters = r.vector(v, 'diameters')
            for x, d in zip(v.items, cfg.diameters):
                if not 0 < d < np.inf:
                    r.fail(x, 'diameters must be above 0 (mm)')
        v = sed.find('mobility_exponent')
        if v is not None:
            cfg.mobility_exponent = r.number(v, 'mobility_exponent')
            if not 0 <= cfg.mobility_exponent <= 2:
                r.fail(v, 'mobility_exponent must be from 0 to 2')
            if sed.find('mobility') is not None:
                r.fail(v, '[sediments] has both mobility and '
                       'mobility_exponent; give one of them')

    # Grid geometry
    v = root.find('grid')
    if v is not None:
        grid = r.table(v, 'grid', set(_GEOM_DEFAULTS))
        for k in _GEOM_DEFAULTS:
            gv = grid.find(k)
            if gv is not None:
                r.geom[k] = r.number_text(gv, k)
                r.geom_from[k] = f'[grid] in {gv.file}'

    _read_bathymetry(r, root, cfg)

    g = cfg.grid
    for k in ('cellside', 'xorigin', 'yorigin', 'rotation'):
        if k in r.geom:
            setattr(g, k, _float(r.geom[k]))
    if cfg.bathymetry_file:
        g.nx = int(_float(r.geom['nx'])) if 'nx' in r.geom else 0
        g.ny = int(_float(r.geom['ny'])) if 'ny' in r.geom else 0
    g.origin_given = 'xorigin' in r.geom or 'yorigin' in r.geom

    # Basement sediment fractions: numbers or maps
    v = sed.find('base_fractions')
    if v is not None:
        if not v.is_array() or not v.items:
            r.fail(v, 'base_fractions must be an array (a number or a '
                   '.grid file for each sediment)')
        if all(x.is_number() for x in v.items):
            cfg.base_fractions = np.array(
                [r.number(x, 'base_fractions') for x in v.items], REAL)
        elif any(x.is_number() for x in v.items):
            r.fail(v, 'base_fractions must be all numbers or all maps')
        else:
            cfg.base_fractions = np.stack(
                [r.map(x, 'base_fractions') for x in v.items], axis=2)

    # Stage 7, choice 3: no sediments are made up
    if not cfg.continue_from:
        for k in ('diameters', 'base_fractions'):
            if sed.find(k) is None:
                at = root.find('sediments')
                at = at.where() if at is not None else f'{path}:1'
                raise InputError(f'{at}: [sediments] {k} is needed (one per '
                                 'sediment), unless the run continues from '
                                 'an earlier result (continue_from)')
        nf = cfg.base_fractions.shape[-1]
        if nf != len(cfg.diameters):
            r.fail(sed.find('base_fractions'), f'base_fractions has {nf} '
                   f'value(s); [sediments] diameters has '
                   f'{len(cfg.diameters)}: give one of each per sediment')

    v = sed.find('mobility')  # The number of sediments is known now
    if v is not None:
        cfg.mobility = r.mobility(v, 'mobility', cfg)
        cfg.mobility_where = v.where()
    v = sed.find('loose_basement')
    if v is not None:
        cfg.loose_basement = r.flag(v, 'loose_basement')
    v = sed.find('rock_wear')
    if v is not None:
        cfg.rock_wear = REAL(r.number(v, 'rock_wear'))
        if not 0 <= cfg.rock_wear < np.inf:
            r.fail(v, 'rock_wear must be 0 or more (m/ka per (m/s)^2)')
        if cfg.loose_basement:
            r.fail(v, 'rock_wear is not used with loose_basement = true; '
                   'remove one of them')
    v = sed.find('roughness')
    if v is not None:
        cfg.roughness = r.vector(v, 'roughness')
        n = len(cfg.diameters) if cfg.diameters is not None else 0
        if len(cfg.roughness) != n:
            r.fail(v, f'roughness needs one value per sediment ({n})')
        for x, k in zip(v.items, cfg.roughness):
            if not 0 < k < np.inf:
                r.fail(x, 'roughness must be above 0 (m)')

    # Initial tectonics (uplift of the initial state, m)
    v = root.find('initial_tectonics')
    if v is not None:
        cfg.initial_tectonics = r.map(v, 'initial_tectonics')

    # Time and sea level
    v = root.find('time')
    if v is not None:
        t = r.table(v, 'time', {'start', 'sealevel', 'step_duration',
                                'step_count', 'sealevel_curve', 'substeps'})
        ts = cfg.time
        for k in ('start', 'sealevel', 'step_duration', 'step_count'):
            if t.find(k) is not None:
                setattr(ts, k, r.number(t.find(k), k))
        # Stage 7, choice 3: a wrong step is an error, not a warning
        x = t.find('step_duration')
        if x is not None and not 0 < ts.step_duration < np.inf:
            r.fail(x, f'[time] step_duration must be above 0 (ka), not '
                   f'{x.text}')
        x = t.find('step_count')
        if x is not None:
            ts.step_count = REAL(_whole(r, x, '[time] step_count'))
        x = t.find('substeps')
        if x is not None:
            ts.substeps = _whole(r, x, '[time] substeps')
        if t.find('sealevel_curve') is not None:
            ts.sealevel_curve = r.curve(t.find('sealevel_curve'),
                                        'sealevel_curve')
        if cont is not None and t.find('start') is not None:
            r.fail(t.find('start'), 'the start time is taken from the '
                   'continue_from file; remove it')

    _read_structure(r, root, cfg)
    _read_groups(r, root, cfg)

    # Wave-induced currents
    v = root.find('wave_currents')
    if v is not None:
        KEYS = ('transport_coefficient', 'drag', 'mixing', 'breaker_index',
                'bed_smoothing')
        OLD = ('factor', 'sed_factor', 'max_depth')
        SIDES = ('west', 'east', 'south', 'north')
        INFLOW = [f'{e}_inflow' for e in SIDES]
        t = r.single(v, 'wave_currents', set(KEYS) | set(OLD) | set(INFLOW) |
                     {f'{k}_curve' for k in INFLOW})
        for k in OLD:
            if t.find(k) is not None:
                r.fail(t.find(k), f'[wave_currents] {k} is no longer used: '
                       'the current and the drift now come from published '
                       'equations; the keys are ' + ', '.join(KEYS) +
                       ' (FILE_FORMATS), all optional')
        w = cfg.wave_currents
        w.on = True
        for k in KEYS:
            x = t.find(k)
            if x is not None:
                setattr(w, k, r.number(x, f'[wave_currents] {k}'))
        if not w.transport_coefficient >= 0:
            r.fail(t, '[wave_currents] transport_coefficient must be 0 or '
                   'more')
        if not w.drag > 0:
            r.fail(t, '[wave_currents] drag must be above 0')
        if not 0 < w.mixing < 0.4:
            r.fail(t, '[wave_currents] mixing must be above 0 and below 0.4')
        if not w.breaker_index > 0:
            r.fail(t, '[wave_currents] breaker_index must be above 0')
        if not 0 <= w.bed_smoothing < np.inf:
            r.fail(t.find('bed_smoothing'), '[wave_currents] bed_smoothing '
                   'must be a finite length (m), 0 (none) or more')
        for i, k in enumerate(INFLOW):
            x = t.find(k)
            what = f'[wave_currents] {k}'
            if x is not None and x.is_string():
                w.inflow[i] = r.string(x, what).lower()
                if w.inflow[i] not in ('none', 'continues'):
                    r.fail(x, f'{what} must be "none", "continues" or the '
                           'supply of each sediment (m3/s)')
            elif x is not None:
                w.inflow[i] = r.vector(x, what)
                if not (np.isfinite(w.inflow[i]).all() and
                        (w.inflow[i] >= 0).all()):
                    r.fail(x, f'{what} must hold finite numbers, 0 or more')
            x = t.find(f'{k}_curve')
            if x is not None:
                if isinstance(w.inflow[i], str):
                    r.fail(x, f'{what}_curve needs {k} with the supply of '
                           'each sediment (m3/s)')
                w.inflow_curve[i] = r.curve(x, f'{what}_curve')

    # Wave fronts
    EDGES = ('west_edge', 'east_edge', 'south_edge', 'north_edge')
    v = root.find('wave_fronts')
    if v is not None:
        DETAILS = {'neighbours', 'roughness', 'friction', 'breaking',
                   'breaker_index', 'transport_efficiency', 'max_change',
                   'onshore_efficiency'} | set(EDGES)
        t = r.single(v, 'wave_fronts', DETAILS | {'transport'})
        w = cfg.wave_fronts
        x = t.find('transport')
        if x is not None:
            w.transport = r.string(x, 'transport').lower()
            if w.transport not in ('average', 'shoreface'):
                r.fail(x, '[wave_fronts] transport must be "average" or '
                       '"shoreface"')
        if w.transport == 'average':
            for k in sorted(DETAILS):
                if t.find(k) is not None:
                    r.fail(t.find(k), f'[wave_fronts] {k} is a setting of '
                           'transport = "shoreface"; add that line, or '
                           f'remove {k}')
        for i, k in enumerate(EDGES):
            x = t.find(k)
            if x is not None:
                word = r.string(x, k).lower()
                if word not in ('open', 'offshore', 'side', 'pinned',
                                'ghost', 'closed'):
                    r.fail(x, f'[wave_fronts] {k} must be "open", '
                           '"offshore", "side", "pinned", "ghost" or '
                           '"closed"')
                w.edges[i] = word
        x = t.find('neighbours')
        if x is not None:
            n = r.number(x, 'neighbours')
            if n not in (0, 4, 8, 16):
                r.fail(x, '[wave_fronts] neighbours must be 0 (fast '
                       'marching), 4, 8 or 16')
            w.neighbours = int(n)
        above = ('roughness', 'breaker_index', 'max_change')
        for k in ('roughness', 'friction', 'breaker_index',
                  'transport_efficiency', 'max_change', 'onshore_efficiency'):
            x = t.find(k)
            if x is not None:
                val = r.number(x, k)
                if not np.isfinite(val) or val < 0 or \
                        (k in above and val == 0):
                    r.fail(x, f'[wave_fronts] {k} must be ' +
                           ('above 0' if k in above else 'at least 0'))
                setattr(w, k, val)
        if w.friction > 0.3:
            r.fail(t.find('friction'), '[wave_fronts] friction must be at '
                   'most 0.3')
        if w.transport_efficiency > 1:
            r.fail(t.find('transport_efficiency'), '[wave_fronts] '
                   'transport_efficiency must be at most 1')
        x = t.find('breaking')
        if x is not None:
            words = '[wave_fronts] breaking must be "irregular", "limit" ' \
                'or a number from 0 to 0.142'
            if x.is_number():
                w.limit = r.number(x, 'breaking')
                if not 0 <= w.limit <= 0.142:
                    r.fail(x, words)
            elif x.is_string() and x.text.lower() in ('irregular', 'limit'):
                if x.text.lower() == 'limit':
                    w.limit = REAL(0.142)
            else:
                r.fail(x, words)
        if w.limit is not None and w.breaker_index is not None:
            r.fail(t.find('breaker_index'), '[wave_fronts] breaker_index is '
                   'for breaking = "irregular"; the sharp limit does not use '
                   'it')
    if not cfg.waves and cfg.growth:
        v = root.find('growth')
        for t in [v] if v.is_table() else v.items:
            if t.find('bed_speed_curve') is not None:
                r.fail(t.find('bed_speed_curve'), '[[growth]] '
                       'bed_speed_curve needs [[wave]] groups')
    for g, t in zip(cfg.waves, root.find('wave').items if cfg.waves
                    else ()):
        if cfg.wave_fronts.transport == 'average' and \
                t.find('sed_factor') is None:
            g.sed_factor = REAL(1)  # The published rates
        if cfg.wave_fronts.transport == 'shoreface':
            if g.factor > 1:
                r.fail(t.find('factor'), '[wave] factor must be 0 to 1 with '
                       '[wave_fronts] transport = "shoreface": it is the '
                       'share of the time the waves act, not a factor on '
                       'their height')

    # Compaction
    v = root.find('compaction')
    if v is not None:
        t = r.single(v, 'compaction', {'porosity', 'decay_length'})
        for k in ('porosity', 'decay_length'):
            if t.find(k) is None:
                r.fail(t, f'[compaction] needs {k} (one value per sediment)')
        cfg.compaction.porosity = r.vector(t.find('porosity'), 'porosity')
        cfg.compaction.decay = r.vector(t.find('decay_length'),
                                        'decay_length')
    _read_backstrip(r, root, cfg)
    _read_synthetic(r, root, cfg)
    _read_provenance(r, root, cfg)
    _read_facies(r, root, cfg)
    _read_fuzzy(r, root, cfg)
    _read_checkpoint(r, root, cfg)
    _read_stability(r, root, cfg)
    _read_budget(r, root, cfg)
    _read_sequence(r, root, cfg)
    read_landform(r, root, cfg)
    read_events(r, root, cfg)
    read_environment(r, root, cfg)
    read_platform(r, root, cfg)
    if cfg.landform.fill_initial_depressions:
        if cfg.bathymetry is None or cfg.continue_from:
            r.fail(root.find('landformDynamics'),
                   'fill_initial_depressions needs a .grid bathymetry and '
                   'no continue_from')
        from .landformDynamics.process import fill_initial
        sea0 = cfg.time.sealevel if cfg.time.sealevel is not None else 0.0
        if len(cfg.time.sealevel_curve):
            sea0 = cfg.time.sealevel_curve(cfg.time.start or REAL(0))
        cfg.bathymetry = fill_initial(cfg.bathymetry, sea0,
                                      cfg.landform.edge)
    cfg.import_notes = r.notes
    return cfg


def _read_stability(r: _Reader, root: Value, cfg: RunConfig):
    v = root.find('stability')
    if v is None:
        return
    t = r.single(v, 'stability', {'diffusion_number', 'cap_factor',
                                  'on_limit'})
    st = cfg.stability
    x = t.find('diffusion_number')
    if x is not None:
        st.diffusion_number = r.number(x, 'diffusion_number')
        if not 0 < st.diffusion_number < np.inf:
            r.fail(x, '[stability] diffusion_number must be a finite number '
                   'above 0')
    x = t.find('cap_factor')
    if x is not None:
        st.cap_factor = r.number(x, 'cap_factor')
        if not (st.cap_factor >= 1 and st.cap_factor <= 1000):
            r.fail(x, '[stability] cap_factor must be from 1 to 1000')
    x = t.find('on_limit')
    if x is not None:
        k = r.string(x, 'on_limit')
        if k not in ('warn', 'stop'):
            r.fail(x, '[stability] on_limit must be "warn" or "stop"')
        st.stop = k == 'stop'


def _read_budget(r: _Reader, root: Value, cfg: RunConfig):
    v = root.find('budget')
    if v is None:
        return
    t = r.single(v, 'budget', {'file'})
    x = t.find('file')
    if x is None:
        r.fail(t, '[budget] needs file (a .csv file name)')
    if not x.is_string():
        r.fail(x, 'file must be a string')
    if not x.text:
        r.fail(x, '[budget] file must not be empty')
    cfg.budget_file = x.text


def _read_sequence(r: _Reader, root: Value, cfg: RunConfig):
    v = root.find('sequence')
    if v is None:
        return
    t = r.single(v, 'sequence', {'file', 'still_move', 'sections', 'points',
                                 'shelf_break_angle', 'smoothing',
                                 'section_file', 'point_file',
                                 'wheeler_file'})
    q = cfg.sequence
    q.on = True
    for key in ('file', 'section_file', 'point_file', 'wheeler_file'):
        x = t.find(key)
        if x is not None:
            if not x.is_string():
                r.fail(x, f'{key} must be a string')
            setattr(q, key, x.text)
    for key, n, what in (('sections', 4, '[x0, y0, x1, y1]'),
                         ('points', 2, '[x, y]')):
        x = t.find(key)
        if x is not None:
            rows = r.rows(x, f'[sequence] {key}')
            for row in rows:
                if len(row) != n:
                    r.fail(x, f'[sequence] {key}: every row is {what} (m)')
            setattr(q, key, [tuple(_float(c) for c in row) for row in rows])
    for a, b, c, d in q.sections:
        if a == c and b == d:
            r.fail(t.find('sections'),
                   '[sequence] sections: a section must have two ends')
    x = t.find('shelf_break_angle')
    if x is not None:
        q.shelf_break_angle = r.number(x, 'shelf_break_angle')
        if not q.shelf_break_angle > 0:
            r.fail(x, '[sequence] shelf_break_angle must be above 0 '
                   '(degrees)')
    x = t.find('smoothing')
    if x is not None:
        q.smoothing = r.number(x, 'smoothing')
        if not q.smoothing >= 0:
            r.fail(x, '[sequence] smoothing must be 0 or more (cells)')
    for key, need in (('section_file', 'sections'), ('wheeler_file',
                                                     'sections'),
                      ('point_file', 'points')):
        if getattr(q, key) and not getattr(q, need):
            r.fail(t.find(key), f'[sequence] {key} needs {need}')
    x = t.find('still_move')
    if x is not None:
        q.still_move = r.number(x, 'still_move')
        if not q.still_move >= 0:
            r.fail(x, '[sequence] still_move must be 0 or more (m)')


def _read_checkpoint(r: _Reader, root: Value, cfg: RunConfig):
    v = root.find('checkpoint')
    if v is None:
        return
    t = r.single(v, 'checkpoint', {'every', 'times', 'keep'})
    c = cfg.checkpoint
    x = t.find('every')
    if x is not None:
        n = r.number(x, 'every')
        if n < 1 or n != np.floor(n):
            r.fail(x, '[checkpoint] every must be a whole number of steps, '
                   '1 or more')
        c.every = int(n)
    x = t.find('times')
    if x is not None:
        c.times = r.vector(x, 'times')
    x = t.find('keep')
    if x is not None:
        k = r.string(x, 'keep')
        if k not in ('last', 'all'):
            r.fail(x, '[checkpoint] keep must be "last" or "all"')
        c.keep_all = k == 'all'
    if not c.on():
        r.fail(t, '[checkpoint] needs every (steps) or times (ka)')


def _whole(r: _Reader, v, what) -> int:
    """A count of steps: a whole number of at least 1 (stage 7, section
    4); an error with the file, line and key otherwise"""
    x = float(r.number(v, what))
    if not np.isfinite(x) or x != np.floor(x) or x < 1:
        r.fail(v, f'{what} must be a whole number of at least 1, not '
               f'{v.text}')
    return int(x)


def _read_structure(r: _Reader, root: Value, cfg: RunConfig):
    v = root.find('structure')
    if v is not None:
        t = r.single(v, 'structure', {'order', 'substeps', 'fold_layers',
                                      'fold_depth_step', 'stack_thrusts'})
        if t.find('fold_layers') is not None:
            cfg.structure.fold_layers = r.flag(t.find('fold_layers'),
                                               'fold_layers')
        if t.find('fold_depth_step') is not None:
            cfg.structure.fold_depth_step = r.number(
                t.find('fold_depth_step'), 'fold_depth_step')
        if t.find('stack_thrusts') is not None:
            cfg.structure.stack_thrusts = r.flag(t.find('stack_thrusts'),
                                                 'stack_thrusts')
        if t.find('order') is not None:
            cfg.structure.order = r.choice(t.find('order'), 'order',
                                           STRUCT_ORDERS)
        x = t.find('substeps')
        if x is not None:
            n = _whole(r, x, '[structure] substeps')
            tx = root.find('time')
            tx = tx.find('substeps') if tx is not None and \
                tx.is_table() else None
            if tx is not None and n != cfg.time.substeps:
                r.fail(x, f'[structure] substeps = {n} and [time] substeps '
                       f'= {cfg.time.substeps} ({tx.where()}) differ; they '
                       'are the same setting: give one')
            cfg.time.substeps = n
    # One number of sub-steps for the processes and the structure
    cfg.structure.substeps = REAL(cfg.time.substeps)

    v = root.find('testing')
    if v is not None:
        t = r.single(v, 'testing', {'no_balance'})
        for k in ('no_balance',):
            if t.find(k) is not None:
                setattr(cfg.testing, k, r.flag(t.find(k), f'[testing] {k}'))

    v = root.find('flexure')
    if v is not None:
        if not v.is_table() or v.table_array:
            r.fail(v, 'flexure must be one table [flexure]')
        t = _copy(v)
        r.merge_includes(t)
        te = t.find('elastic_thickness')
        age = t.find('plate_age')
        if te is None and age is None:
            r.fail(t, '[flexure] needs elastic_thickness (m; 0: local '
                   'isostasy) or plate_age (Ma)')
        if te is not None and age is not None:
            r.fail(age, '[flexure]: give elastic_thickness or plate_age, '
                   'not both')
        if te is not None and te.is_number() and \
                parse_prefix(te.text)[0] < 0:
            r.fail(te, 'elastic_thickness must be 0 (local isostasy) or '
                   'more')
        keys = {'elastic_thickness': 'te', 'mantle_density': 'mantle_density',
                'sediment_density': 'sed_density',
                'water_density': 'water_density',
                'tectonic_density': 'tect_density',
                'youngs_modulus': 'young', 'poisson_ratio': 'poisson',
                'plate_age': 'plate_age', 'isotherm': 'isotherm',
                'mantle_temperature': 'mantle_temperature',
                'thermal_diffusivity': 'thermal_diffusivity',
                'plate_spacing': 'plate_spacing',
                'update_interval': 'update_interval'}
        edges = ('west_edge', 'east_edge', 'south_edge', 'north_edge')
        r.check_keys(t, 'flexure', set(keys) | set(edges))
        f = cfg.flexure
        for k, a in keys.items():
            x = t.find(k)
            if x is None:
                continue
            if k in ('elastic_thickness', 'plate_age') and not x.is_number():
                m = r.map(x, k)
                if not (m >= 0).all():
                    r.fail(x, k + ': values must be 0 or more')
                if k == 'elastic_thickness':
                    f.te, f.te_map = REAL(max(float(m.max()), 0.0)), m
                else:
                    f.plate_age, f.plate_age_map = REAL(0), m
                continue
            setattr(f, a, r.number(x, k))
        if f.plate_age_map is None and age is not None and \
                not f.plate_age >= 0:
            r.fail(age, 'plate_age must be 0 or more (Ma)')
        if age is not None:
            f.te = REAL(1)  # flexure on; Te from the plate age
        for i, k in enumerate(edges):
            x = t.find(k)
            if x is not None:
                f.edges[i] = r.string(x, k).lower()
                if f.edges[i] not in ('open', 'broken', 'fixed'):
                    r.fail(x, k + ' must be "open", "broken" or "fixed"')
        if not (f.plate_spacing >= 0 and f.update_interval >= 0):
            r.fail(t, '[flexure] plate_spacing and update_interval must be '
                   '0 or more')
        if not (0 < f.isotherm < f.mantle_temperature and
                f.thermal_diffusivity > 0):
            r.fail(t, '[flexure] needs 0 < isotherm < mantle_temperature '
                   'and thermal_diffusivity above 0')

    _read_horizontal_motion(r, root, cfg)

    v = root.find('stream_power')
    if v is not None:
        if not v.is_table() or v.table_array:
            r.fail(v, 'stream_power must be one table [stream_power]')
        t = _copy(v)
        r.merge_includes(t)
        k = t.find('erodibility')
        if k is None or not k.is_number() or \
                not parse_prefix(k.text)[0] > 0:
            r.fail(t, '[stream_power] needs erodibility above 0')
        keys = {'erodibility': 'k', 'm': 'm', 'n': 'n', 'runoff': 'runoff',
                'transport': 'transport', 'sediment_erodibility': 'sed_k',
                'plume_length': 'plume_length',
                'rain_gradient': 'rain_gradient',
                'wind_azimuth': 'wind_azimuth', 'windward_factor': 'windward'}
        r.check_keys(t, 'stream_power', set(keys))
        for k, a in keys.items():
            if t.find(k) is not None:
                setattr(cfg.stream_power, a, r.number(t.find(k), k))

    v = root.find('hillslope')
    if v is not None:
        t = r.single(v, 'hillslope', {'diffusivity', 'critical_slope'})
        if t.find('diffusivity') is None:
            r.fail(t, '[hillslope] needs diffusivity (m2/ka)')
        h = cfg.hillslope
        h.diffusivity = r.number(t.find('diffusivity'), 'diffusivity')
        if t.find('critical_slope') is not None:
            h.critical_slope = r.number(t.find('critical_slope'),
                                        'critical_slope')

    _read_slope_failure(r, root, cfg)
    _read_karst(r, root, cfg)
    _read_cementation(r, root, cfg)
    _read_tide(r, root, cfg)
    _read_pelagic(r, root, cfg)
    _read_organic(r, root, cfg)
    _read_salt(r, root, cfg)

    v = root.find('maps')
    if v is not None:
        t = r.single(v, 'maps', {'erosion'})
        if t.find('erosion') is not None:
            cfg.map_erosion = r.flag(t.find('erosion'), 'erosion')

    v = root.find('thrust_sequence')
    if v is not None:
        t = r.single(v, 'thrust_sequence', {'faults', 'rule', 'slip',
                                            'critical_taper'})
        q = cfg.thrust_seq
        if t.find('faults') is None:
            r.fail(t, '[thrust_sequence] needs faults (fault numbers in '
                   'their order)')
        q.faults = r.vector(t.find('faults'), 'faults')
        x = t.find('rule')
        if x is None:
            r.fail(t, '[thrust_sequence] needs rule ("slip" or "taper")')
        q.rule = r.choice(x, 'rule', SEQUENCE_RULES)
        if q.rule not in (1, 2):
            r.fail(x, 'rule must be "slip" or "taper"')
        x = t.find('slip')
        if x is not None:
            if x.is_number():
                q.slip = np.array([r.number(x, 'slip')], REAL)
            else:
                q.slip = r.vector(x, 'slip')
        if q.rule == 1 and not q.slip.size:
            r.fail(t, 'rule = "slip" needs slip (m)')
        if t.find('critical_taper') is not None:
            q.critical_taper = r.number(t.find('critical_taper'),
                                        'critical_taper')

    v = root.find('thermal')
    if v is not None:
        if not v.is_table() or v.table_array:
            r.fail(v, 'thermal must be one table [thermal]')
        t = _copy(v)
        r.merge_includes(t)
        for k in ('beta', 'rift_end'):
            if t.find(k) is None:
                r.fail(t, f'[thermal] needs {k}')
        r.check_keys(t, 'thermal', {'beta', 'rift_end', 'time_constant',
                                    'e0'})
        th = cfg.thermal
        th.beta = r.map(t.find('beta'), 'beta')
        th.rift_end = r.number(t.find('rift_end'), 'rift_end')
        if t.find('time_constant') is not None:
            th.tau = r.number(t.find('time_constant'), 'time_constant')
        if t.find('e0') is not None:
            th.e0 = r.number(t.find('e0'), 'e0')


def _read_horizontal_motion(r: _Reader, root, cfg):
    """[[horizontal_motion]]: start, end (ka), east, north (m moved over
    the window, a number or a map)"""
    v = root.find('horizontal_motion')
    if v is None:
        return
    if v.is_table():
        tabs = [v]
    elif v.is_array() and v.table_array:
        tabs = list(v.items)
    else:
        r.fail(v, 'horizontal_motion must be tables [[horizontal_motion]]')
    for t0 in tabs:
        t = r.table(t0, 'horizontal_motion',
                    {'start', 'end', 'east', 'north'})
        m = HorizontalMotion()
        for k in ('start', 'end'):
            if t.find(k) is None:
                r.fail(t, f'[[horizontal_motion]] needs {k} (ka)')
            setattr(m, k, r.number(t.find(k), k))
        if not m.end > m.start:
            r.fail(t, '[[horizontal_motion]]: end must be after start')
        if t.find('east') is None and t.find('north') is None:
            r.fail(t, '[[horizontal_motion]] needs east and/or north (m)')
        for k in ('east', 'north'):
            x = t.find(k)
            if x is None:
                continue
            if x.is_number():
                setattr(m, k, np.full((1, 1), r.number(x, k), REAL))
            else:
                setattr(m, k, r.map(x, k))
        cfg.horizontal_motion.append(m)


def _numbers(r: _Reader, t, obj, keys):
    for k in keys:
        x = t.find(k)
        if x is not None:
            setattr(obj, k, r.number(x, k))


def _read_slope_failure(r: _Reader, root: Value, cfg: RunConfig):
    v = root.find('slope_failure')
    if v is None:
        return
    t = r.single(v, 'slope_failure', {'critical_angle', 'runout_angle',
                                      'fine_diameter', 'turbidite_angle',
                                      'bedrock', 'submarine_only',
                                      'failure_depth'})
    f = cfg.slope_failure
    x = t.find('critical_angle')
    if x is None:
        r.fail(t, '[slope_failure] needs critical_angle (degrees, one '
               'value per sediment)')
    f.critical_angle = r.vector(x, 'critical_angle')
    _numbers(r, t, f, ('runout_angle', 'fine_diameter', 'turbidite_angle',
                       'failure_depth'))
    for k in ('bedrock', 'submarine_only'):
        x = t.find(k)
        if x is not None:
            setattr(f, k, r.flag(x, k))


def _read_karst(r: _Reader, root: Value, cfg: RunConfig):
    v = root.find('karst')
    if v is None:
        return
    t = r.single(v, 'karst', {'rate', 'soluble', 'cover', 'time_curve'})
    k = cfg.karst
    x = t.find('rate')
    if x is None:
        r.fail(t, '[karst] needs rate (m of soluble sediment dissolved per '
               'ka above the sea)')
    k.rate = r.number(x, 'rate')
    x = t.find('soluble')
    if x is None:
        r.fail(t, '[karst] needs soluble (the sediments that dissolve, 1 = '
               'SED1, ...)')
    k.soluble = r.vector(x, 'soluble')
    _numbers(r, t, k, ('cover',))
    if t.find('time_curve') is not None:
        k.time_curve = r.curve(t.find('time_curve'), 'time_curve')


def _read_tide(r: _Reader, root: Value, cfg: RunConfig):
    v = root.find('tide')
    if v is None:
        return
    t = r.single(v, 'tide', {'range', 'factor', 'critical_velocity',
                             'period', 'open_depth', 'excursion',
                             'time_curve'})
    d = cfg.tide
    x = t.find('range')
    if x is None:
        r.fail(t, '[tide] needs range (tidal range, m)')
    d.range = r.number(x, 'range')
    x = t.find('factor')
    if x is None:
        r.fail(t, '[tide] needs factor (erosion rate, m/ka)')
    d.factor = r.number(x, 'factor')
    x = t.find('critical_velocity')
    if x is None:
        r.fail(t, '[tide] needs critical_velocity (m/s, one value per '
               'sediment)')
    d.critical_velocity = r.vector(x, 'critical_velocity')
    _numbers(r, t, d, ('period', 'open_depth', 'excursion'))
    if t.find('time_curve') is not None:
        d.time_curve = r.curve(t.find('time_curve'), 'time_curve')


def _read_pelagic(r: _Reader, root: Value, cfg: RunConfig):
    v = root.find('pelagic')
    if v is None:
        return
    t = r.single(v, 'pelagic', {'rate', 'composition', 'hemipelagic',
                                'hemipelagic_composition', 'shore_length',
                                'min_depth', 'full_depth', 'carbonate',
                                'lysocline', 'ccd', 'time_curve'})
    p = cfg.pelagic
    _numbers(r, t, p, ('rate', 'hemipelagic'))
    if t.find('rate') is None and t.find('hemipelagic') is None:
        r.fail(t, '[pelagic] needs rate (pelagic rain, m/ka) or hemipelagic '
               '(rain at the shore, m/ka)')
    x = t.find('composition')
    if x is None:
        r.fail(t, '[pelagic] needs composition (parts of each sediment in '
               'the rain)')
    p.composition = r.vector(x, 'composition')
    x = t.find('hemipelagic_composition')
    if x is not None:
        p.hemipelagic_composition = r.vector(x, 'hemipelagic_composition')
    _numbers(r, t, p, ('shore_length', 'min_depth', 'full_depth'))
    x = t.find('carbonate')
    if x is not None:
        p.carbonate = r.vector(x, 'carbonate')
    _numbers(r, t, p, ('lysocline', 'ccd'))
    if t.find('time_curve') is not None:
        p.time_curve = r.curve(t.find('time_curve'), 'time_curve')


def _read_organic(r: _Reader, root: Value, cfg: RunConfig):
    v = root.find('organic')
    if v is None:
        return
    t = r.single(v, 'organic', {'productivity', 'productivity_map',
                                'burial_max', 'burial_rate',
                                'anoxic_efficiency', 'anoxic_rate',
                                'hardground_rate', 'omz_top', 'omz_bottom',
                                'stagnant_depth', 'dry_density',
                                'time_curve'})
    o = cfg.organic
    x = t.find('productivity')
    if x is None:
        r.fail(t, '[organic] needs productivity (primary production, '
               'gC/m2/a)')
    o.productivity = r.number(x, 'productivity')
    x = t.find('productivity_map')
    if x is not None:
        o.productivity_map = r.map(x, 'productivity_map')
    _numbers(r, t, o, ('burial_max', 'burial_rate', 'anoxic_efficiency',
                       'anoxic_rate', 'hardground_rate',
                       'omz_top', 'omz_bottom', 'stagnant_depth',
                       'dry_density'))
    if t.find('time_curve') is not None:
        o.time_curve = r.curve(t.find('time_curve'), 'time_curve')


def _read_cementation(r: _Reader, root: Value, cfg: RunConfig):
    v = root.find('cementation')
    if v is None:
        return
    t = r.single(v, 'cementation', {'from', 'to', 'marine_rate',
                                    'marine_depth', 'marine_max_depth',
                                    'meteoric_rate', 'meteoric_depth',
                                    'time_curve'})
    c = cfg.cementation
    x = t.find('from')
    if x is None:
        r.fail(t, '[cementation] needs from (the sediments that are '
               'cemented, 1 = SED1, ...)')
    c.from_ = r.vector(x, 'from')
    x = t.find('to')
    if x is None:
        r.fail(t, '[cementation] needs to (the cemented sediment of each in '
               'from)')
    c.to = r.vector(x, 'to')
    if t.find('marine_rate') is None and t.find('meteoric_rate') is None:
        r.fail(t, '[cementation] needs marine_rate or meteoric_rate (part '
               'cemented per ka)')
    _numbers(r, t, c, ('marine_rate', 'marine_depth', 'marine_max_depth',
                       'meteoric_rate', 'meteoric_depth'))
    if t.find('time_curve') is not None:
        c.time_curve = r.curve(t.find('time_curve'), 'time_curve')


def _read_salt(r: _Reader, root: Value, cfg: RunConfig):
    v = root.find('salt')
    if v is None:
        return
    t = r.single(v, 'salt', {'thickness', 'roof', 'viscosity',
                             'salt_density', 'overburden_density',
                             'water_density', 'load_spread'})
    a = cfg.salt
    if t.find('thickness') is None:
        r.fail(t, '[salt] needs thickness (m, a number or a map)')
    for k in ('thickness', 'roof'):  # a number, or a map
        x = t.find(k)
        if x is None:
            continue
        if x.is_number():
            setattr(a, k, r.number(x, k))
        else:
            setattr(a, k + '_map', r.map(x, k))
    _numbers(r, t, a, ('viscosity', 'salt_density', 'overburden_density',
                       'water_density', 'load_spread'))


def _read_backstrip(r: _Reader, root: Value, cfg: RunConfig):
    v = root.find('backstrip')
    if v is None:
        return
    t = r.single(v, 'backstrip', {'grain_density', 'mantle_density',
                                  'water_density'})
    b = cfg.backstrip
    b.on = True
    x = t.find('grain_density')
    if x is not None:
        if x.is_number():
            b.grain_density = np.array([r.number(x, 'grain_density')], REAL)
        else:
            b.grain_density = r.vector(x, 'grain_density')
    _numbers(r, t, b, ('mantle_density', 'water_density'))


def _read_bedrock_units(r: _Reader, root: Value, cfg: RunConfig):
    v = root.find('bedrock_unit')
    if v is None:
        return
    if v.is_table():
        tabs = [v]
    elif v.is_array() and v.table_array:
        tabs = list(v.items)
    else:
        r.fail(v, 'bedrock_unit must be a table [bedrock_unit] or tables '
               '[[bedrock_unit]]')
    keys = {'base', 'erodibility', 'fractions'}
    tabs = [r.table(t, 'bedrock_unit', keys) for t in tabs]
    for t in tabs:
        if t.find('erodibility') is None:
            r.fail(t, '[bedrock_unit] needs erodibility')
    for t in tabs:
        u = BedrockUnit()
        x = t.find('base')
        if x is None:
            r.fail(t, '[[bedrock_unit]] needs base (elevation of its base, '
                   'm: a number or a map)')
        if x.is_number():
            u.base = r.number(x, 'base')
        else:
            u.base_map = r.map(x, 'base')
        u.erodibility = r.number(t.find('erodibility'), 'erodibility')
        x = t.find('fractions')
        if x is not None:
            u.fractions = r.vector(x, 'fractions')
        cfg.bedrock.append(u)


def _read_fuzzy(r: _Reader, root: Value, cfg: RunConfig):
    """[[fuzzy_set]] and [[fuzzy_rule]]: fuzzy-logic growth rules of the
    [[growth]] groups (processes/fuzzy.py)"""
    from .processes.fuzzy import VARIABLES
    for t in _tables(r, root, 'fuzzy_set', {'name', 'variable', 'points'},
                     'name'):
        name = r.string(t.find('name'), 'name')
        if not name or name.startswith('not ') or name in cfg.fuzzy_sets:
            r.fail(t.find('name'), f'[[fuzzy_set]] name {name!r} must be '
                   'new, not empty and not start with "not "')
        x = t.find('variable')
        if x is None:
            r.fail(t, f'[[fuzzy_set]] {name} needs variable')
        var = r.string(x, 'variable')
        if var not in VARIABLES:
            r.fail(x, '[[fuzzy_set]] variable must be one of: ' +
                   ', '.join(VARIABLES))
        x = t.find('points')
        if x is None:
            r.fail(t, f'[[fuzzy_set]] {name} needs points')
        pts = []
        for row in r.rows(x, 'points'):
            if len(row) != 2:
                r.fail(x, '[[fuzzy_set]] points are [value, degree] rows')
            pts.append((_float(row[0]), _float(row[1])))
        if len(pts) < 2 or any(b[0] <= a[0] for a, b in zip(pts, pts[1:])) \
                or any(not 0 <= p[1] <= 1 for p in pts):
            r.fail(x, f'[[fuzzy_set]] {name}: at least 2 points, values '
                   'increasing, degrees 0 to 1')
        if var == 'growth' and not any(p[1] > 0 for p in pts):
            r.fail(x, f'[[fuzzy_set]] {name}: a growth set needs a degree '
                   'above 0')
        cfg.fuzzy_sets[name] = (var, np.array(pts))
    for t in _tables(r, root, 'fuzzy_rule', {'growth', 'when', 'then'},
                     'then'):
        gi = 1
        if t.find('growth') is not None:
            gi = r.number(t.find('growth'), 'growth')
        if gi != int(gi) or not 1 <= gi <= len(cfg.growth):
            r.fail(t, f'[[fuzzy_rule]] growth ({float(gi):g}) must be a '
                   f'[[growth]] group, 1 to {len(cfg.growth)}')
        then = r.string(t.find('then'), 'then')
        if then not in cfg.fuzzy_sets or cfg.fuzzy_sets[then][0] != 'growth':
            r.fail(t.find('then'), f'[[fuzzy_rule]] then {then!r} must be a '
                   '[[fuzzy_set]] of the variable growth')
        conds = []
        x = t.find('when')
        if x is None or not x.is_array() or not x.items:
            r.fail(t, '[[fuzzy_rule]] needs when = ["set", "not set", ...]')
        for it in x.items:
            c = r.string(it, 'when')
            neg = c.startswith('not ')
            name = c[4:].strip() if neg else c
            if name not in cfg.fuzzy_sets or \
                    cfg.fuzzy_sets[name][0] == 'growth':
                r.fail(it, f'[[fuzzy_rule]] when {c!r}: not a [[fuzzy_set]] '
                       'of water_depth, wave_energy, clastic_rate or slope')
            if cfg.fuzzy_sets[name][0] == 'wave_energy' and not cfg.waves:
                r.fail(it, '[[fuzzy_rule]] wave_energy needs [[wave]] groups')
            conds.append((name, neg))
        cfg.fuzzy_rules.append((int(gi) - 1, conds, then))
    ruled = {g for g, _, _ in cfg.fuzzy_rules}
    for i in sorted(ruled):
        g = cfg.growth[i]
        if len(g.level_curve) or len(g.energy_curve) or \
                len(g.clarity_curve) or len(g.bed_speed_curve) or \
                g.factory or \
                g.surface_light is not None or g.light_extinction is not None:
            raise InputError(f'[[growth]] {i + 1} has [[fuzzy_rule]]s: its '
                             'rate comes from them; remove level_curve, '
                             'energy_curve, clarity_curve, bed_speed_curve, '
                             'factory and the light keys')


def _tables(r: _Reader, root: Value, name, keys, required):
    """Tables [name] or [[name]], includes merged and keys checked; each
    must give required"""
    v = root.find(name)
    if v is None:
        return []
    if v.is_table():
        tabs = [v]
    elif v.is_array() and v.table_array:
        tabs = list(v.items)
    else:
        r.fail(v, f'{name} must be a table [{name}] or tables [[{name}]]')
    out = []
    for t in tabs:
        t = r.table(t, name, keys)
        if t.find(required) is None:
            r.fail(t, f'[{name}] needs {required}')
        out.append(t)
    return out


def _read_synthetic(r: _Reader, root: Value, cfg: RunConfig):
    sy = cfg.synthetic
    v = root.find('synthetic')
    if v is not None:
        t = r.single(v, 'synthetic', {
            'matrix_velocity', 'grain_density', 'porosity', 'decay_length',
            'fluid_velocity', 'fluid_density', 'basement_velocity',
            'basement_density', 'replacement_velocity', 'datum', 'frequency',
            'sample_interval', 'length', 'well_step'})
        sy.on = True
        if t.find('matrix_velocity') is None:
            r.fail(t, '[synthetic] needs matrix_velocity (m/s: one value, '
                   'or one per sediment)')
        for k, attr in (('matrix_velocity', 'matrix_velocity'),
                        ('grain_density', 'grain_density'),
                        ('porosity', 'porosity'), ('decay_length', 'decay')):
            x = t.find(k)
            if x is None:
                continue
            if x.is_number():
                setattr(sy, attr, np.array([r.number(x, k)], REAL))
            else:
                setattr(sy, attr, r.vector(x, k))
        if t.find('decay_length') is not None and t.find('porosity') is None:
            r.fail(t.find('decay_length'), '[synthetic] decay_length needs '
                   'porosity')
        _numbers(r, t, sy, ('fluid_velocity', 'fluid_density',
                            'basement_velocity', 'basement_density',
                            'replacement_velocity', 'datum', 'frequency',
                            'sample_interval', 'length', 'well_step'))
        sy.has_datum = t.find('datum') is not None

    def rng(x, what):
        if x.is_number():
            a = r.number(x, what)
            return a, a
        if not x.is_array() or len(x.items) != 2 or \
                not x.items[0].is_number() or not x.items[1].is_number():
            r.fail(x, f'{what} must be a number or [min, max]')
        a, b = _float(x.items[0].text), _float(x.items[1].text)
        if b < a:
            r.fail(x, f'{what} = [min, max] with max < min')
        return a, b

    for t in _tables(r, root, 'seismic', {'file', 'x', 'y', 'every'},
                     'file'):
        s = SeismicSection()
        x = t.find('file')
        if not x.is_string():
            r.fail(x, 'file must be a string')
        s.file = x.text
        if not (has_extension(s.file, '.sgy') or
                has_extension(s.file, '.segy')):
            r.fail(x, '[[seismic]] file must end in .sgy or .segy')
        if t.find('x') is not None:
            s.has_x = True
            s.x0, s.x1 = rng(t.find('x'), 'x')
        if t.find('y') is not None:
            s.has_y = True
            s.y0, s.y1 = rng(t.find('y'), 'y')
        if t.find('every') is not None:
            s.every = r.number(t.find('every'), 'every')
        sy.seismic.append(s)
    for t in _tables(r, root, 'well', {'name', 'x', 'y', 'file'}, 'name'):
        w = SyntheticWell()
        for k in ('x', 'y'):
            if t.find(k) is None:
                r.fail(t, f'[[well]] needs {k} (m from the grid origin)')
        x = t.find('name')
        if not x.is_string():
            r.fail(x, 'name must be a string')
        w.name = x.text
        w.x = r.number(t.find('x'), 'x')
        w.y = r.number(t.find('y'), 'y')
        if t.find('file') is not None:
            if not t.find('file').is_string():
                r.fail(t.find('file'), 'file must be a string')
            w.file = t.find('file').text
        if not w.name or '/' in w.name or '\\' in w.name:
            r.fail(x, '[[well]] name must be a plain, non-empty name')
        if w.file and not has_extension(w.file, '.las'):
            r.fail(t.find('file'), '[[well]] file must end in .las')
        sy.wells.append(w)
    if not sy.on and (sy.seismic or sy.wells):
        r.fail(root.find('well' if not sy.seismic else 'seismic'),
               '[[seismic]] and [[well]] need a [synthetic] table (the '
               'velocities and the wavelet)')


def _read_facies(r: _Reader, root: Value, cfg: RunConfig):
    def rng(v, what):  # [min, max]
        if not v.is_array() or len(v.items) != 2 or \
                not v.items[0].is_number() or not v.items[1].is_number():
            r.fail(v, f'[[facies]] {what} must be [min, max]')
        a = _float(v.items[0].text)
        b = _float(v.items[1].text)
        if b < a:
            r.fail(v, f'[[facies]] {what} = [min, max] with max < min')
        return a, b

    keys = {'name', 'water_depth', 'sediments', 'fraction', 'thickness',
            'environments', 'net'}
    for t in _tables(r, root, 'facies', keys, 'name'):
        f = FaciesClass()
        x = t.find('name')
        if not x.is_string():
            r.fail(x, 'name must be a string')
        f.name = x.text
        if not f.name or any(c in f.name for c in ' \t/\\,'):
            r.fail(x, '[[facies]] name must be a non-empty name without '
                   'spaces, commas or slashes')
        x = t.find('water_depth')
        if x is not None:
            f.has_depth = True
            f.depth_min, f.depth_max = rng(x, 'water_depth')
        x = t.find('thickness')
        if x is not None:
            f.has_thickness = True
            f.thickness_min, f.thickness_max = rng(x, 'thickness')
        if t.find('sediments') is not None and t.find('fraction') is None:
            r.fail(t.find('sediments'), '[[facies]] sediments needs '
                   'fraction = [min, max] (part of the deposit made of them)')
        x = t.find('fraction')
        if x is not None:
            if t.find('sediments') is None:
                r.fail(x, '[[facies]] fraction needs sediments (the grain '
                       'classes counted, 1 = SED1, ...)')
            f.has_fraction = True
            f.fraction_min, f.fraction_max = rng(x, 'fraction')
            for k in r.vector(t.find('sediments'), 'sediments'):
                if k != np.floor(k):
                    r.fail(t.find('sediments'), '[[facies]] sediments must '
                           'be whole numbers (1 = SED1, ...)')
                f.sediments.append(int(k))
        x = t.find('environments')
        if x is not None:
            items = x.items if x.is_array() else [x]
            for it in items:
                name = r.string(it, 'environments').lower()
                if name not in ENV_CLASS_NAMES[1:]:
                    r.fail(it, '[[facies]] environments must name classes '
                           'of [paleoEnvironment.classes]: ' +
                           ', '.join(ENV_CLASS_NAMES[1:]))
                f.environments.append(ENV_CLASS_NAMES.index(name))
            if not f.environments:
                r.fail(x, '[[facies]] environments needs one or more names')
        x = t.find('net')
        if x is not None:
            f.net = r.flag(x, 'net')
        cfg.facies.append(f)


def _read_provenance(r: _Reader, root: Value, cfg: RunConfig):
    v = root.find('provenance')
    if v is None:
        return
    t = r.single(v, 'provenance', {'basement', 'channel', 'growth',
                                   'pelagic', 'bedrock_unit',
                                   'edge_inflow'})
    p = cfg.provenance
    p.on = True

    def text(x, key):
        if not x.is_string():
            r.fail(x, f'{key} must be a string')
        return x.text

    def names(key):  # A name, or an array of names
        x = t.find(key)
        if x is None:
            return None
        if x.is_array():
            out = []
            for e in x.items:
                if not e.is_string():
                    r.fail(e, f'{key} must be a name or an array of names')
                out.append(e.text)
            if not out:
                r.fail(x, f'{key} must not be empty')
            return out
        return [text(x, key)]

    x = t.find('basement')
    if x is not None:
        p.basement = text(x, 'basement')
    x = t.find('pelagic')
    if x is not None:
        p.pelagic = text(x, 'pelagic')
    x = t.find('edge_inflow')
    if x is not None:
        p.edge_inflow = text(x, 'edge_inflow')
    if cfg.continue_from:
        r.fail(t, '[provenance] cannot be used with continue_from (the '
               'result keeps no sources)')
    for key in ('channel', 'growth', 'bedrock_unit'):
        out = names(key)
        if out is not None:
            setattr(p, key, out)
