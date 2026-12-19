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
"""Input of the coastal high-energy events: the [highEnergyEvents] table.

[highEnergyEvents]
event_times = [12.0, 30.5]      # ka; or recurrence and first_event
recurrence = 5.0                # ka between events
first_event = 2.5               # ka, time of the first event
shore_flow_depth = 5.0          # m, flow depth at the shoreline
froude_number = 0.9             # speed = Froude * sqrt(g * depth)
inundation_distance = 600.0     # m, run-up limit: the water surface
                                # changes linearly from the shore to
runup_height = 0.0              # m above sea level at this distance
source_depth = 10.0             # m, shoreface eroded down to this depth
source_thickness = 0.1          # m eroded from the shoreface per event
grain_density = 2650.0          # kg/m3
settling = "dietrich"           # or "ferguson_church"
flow_surface = "linear"         # or "friction": the water surface falls
                                # along the flow by the Manning friction
                                # slope Fr^2 g n^2 / h^(1/3); the
                                # inundation and run-up are then results
                                # "wave" (EXPERIMENTAL, see FILE_FORMATS
                                # 4v): the event is computed as a wave
                                # (wave1d.py): wave_count sine waves,
                                # crest then trough, enter at the depth
                                # source_depth and run up and back down
                                # the coast along the distance from the
                                # sea (1D shallow-water equations, Manning
                                # friction); the sand is taken up and laid
                                # down where the flow holds more or less
                                # than its capacity, on the shoreface,
                                # the beach band and (with land_erosion)
                                # the land (no source_thickness,
                                # shore_flow_depth or froude_number)
land_roughness = 0.0            # Manning n of the land for "friction"
                                # (0: fitted so the flow reaches
                                # inundation_distance) and "wave" (0:
                                # 0.03)
wave_height = 0.0               # m, crest of the wave above sea level at
                                # source_depth, for "wave" (0: fitted at
                                # the first event so the flow reaches
                                # inundation_distance, then kept)
wave_period = 1200.0            # s, for "wave"
wave_count = 1                  # for "wave": waves in the train, each
                                # of wave_height and wave_period
saturation = 0.02               # for "wave" with "pickup": the highest
                                # volume concentration of the suspended
                                # load (Sugawara et al. 2014: 0.02)
slope_effect = 5.0              # for "wave" with "pickup": bed load is
                                # cut by slope_effect x the bed slope
                                # along the flow (Sugawara et al. 2014)
beach_roughness = 0.0           # for "wave": Manning n of the sea floor
                                # and the beach band (0: land_roughness)
bed_roughness = 0.0             # for "wave" sand: Manning n for the bed
                                # shear that moves sand; 0: the ground's
                                # own (land_roughness, beach_roughness);
                                # 0.03 (a sand bed): the drag of plants
                                # and buildings slows the flow but moves
                                # no sand (the smaller of the two is used)
shelf_distance = []             # for "wave": a measured shelf, m seaward
shelf_depth = []                # of the shoreline and m below sea level;
                                # joined where it is as deep as the
                                # model's seaward edge, so the wave comes
                                # in from the shelf and steepens over it
bed_feedback = false            # for "wave": the bed changes the flow
                                # during the event (otherwise the flow
                                # runs on the bed before the event)
beach_width = 0.0               # m, for "wave": land up to this distance
                                # from the shore is eroded (the beach and
                                # its berm); land beyond only receives
                                # sand unless land_erosion is set
wave_capacity = "suspension"    # for "wave": the load the flow holds, in
                                # suspension (Smith and McLean 1977, as
                                # the sand-sheet inversion) or as the
                                # Engelund and Hansen (1967) total load
                                # ("engelund_hansen"), or picked up by
                                # the bore against settling with bed
                                # load (Takahashi et al. 2000, with the
                                # coefficients of Takahashi et al. 2011,
                                # "pickup")
land_erosion = false            # true: where the flow carries less sand
                                # than it can hold in suspension (Smith
                                # and McLean 1977 reference concentration,
                                # as the sand-sheet inversion), it takes
                                # the difference from the land and lays
                                # nothing there

[[highEnergyEvents.flood]]       # inland extreme or outburst floods
times = [20.0]                  # ka; or recurrence and first_event
x = 2500.0                      # m, where the flood enters the grid
y = 400.0
peak_discharge = 5000.0         # m3/s, held for the duration
duration = 6.0                  # hours
transport_factor = 1.0e6        # as sed_factor of [[sheet_flow]], for the
                                # flood's own duration
plume_length = 2000.0           # m, as for [[sheet_flow]]
channel_width = 60.0            # m, for the flow depth and speed
roughness = 0.04                # Manning n
transport = "factor"            # or "engelund_hansen": the capacity of
                                # each cell from the Engelund and Hansen
                                # (1967) total load of the channel at the
                                # cell's discharge and slope (no factor)
grain_size = 0.0                # mm, for "engelund_hansen" (0: the
                                # median of the bed at the entry)
keep_slope = false              # true: an increment of the flood never
                                # cuts a cell more than half its drop to
                                # the cell its water goes to (no pits that
                                # stop the flow) and the flood is resolved
                                # in up to 200000 increments (else 500)

No table: no events. The coastal events run when event_times or a
recurrence is given; the floods when [[highEnergyEvents.flood]] is given.
"""

from __future__ import annotations

from dataclasses import dataclass, field

SETTLING_NAMES = {'dietrich': 0, 'ferguson_church': 1}
FLOW_SURFACES = ('linear', 'friction', 'wave')
TRANSPORTS = ('factor', 'engelund_hansen')
WAVE_CAPACITIES = ('suspension', 'engelund_hansen', 'pickup')
_FLOOD_KEYS = ('times', 'recurrence', 'first_event', 'x', 'y',
               'peak_discharge', 'duration', 'transport_factor',
               'plume_length', 'channel_width', 'roughness', 'transport',
               'grain_size', 'keep_slope')
_KEYS = ('event_times', 'recurrence', 'first_event', 'shore_flow_depth',
         'froude_number', 'inundation_distance', 'runup_height',
         'source_depth',
         'source_thickness', 'grain_density', 'land_roughness',
         'wave_height', 'wave_period', 'wave_count', 'saturation', 'slope_effect',
         'beach_width', 'beach_roughness', 'bed_roughness',
         'settling', 'shelf_distance', 'shelf_depth',
         'flow_surface', 'wave_capacity', 'land_erosion', 'bed_feedback',
         'flood')


@dataclass
class FloodSettings:
    times: list = field(default_factory=list)          # ka
    recurrence: float = 0.0                            # ka
    first_event: float = 0.0                           # ka
    x: float = 0.0                                     # m
    y: float = 0.0                                     # m
    peak_discharge: float = 0.0                        # m3/s
    duration: float = 6.0                              # hours
    transport_factor: float = 0.0
    plume_length: float = 2000.0                       # m
    channel_width: float = 50.0                        # m
    roughness: float = 0.04                            # Manning n
    transport: str = 'factor'                          # or engelund_hansen
    grain_size: float = 0.0                            # mm (0: median)
    keep_slope: bool = False

    def times_between(self, begin, end):
        return _times(self.times, self.recurrence, self.first_event, begin,
                      end)


def _times(listed, recurrence, first, begin, end):
    if listed:
        return [t for t in listed if begin <= t < end]
    if recurrence <= 0:
        return []
    out = []
    k = max(0, int((begin - first) // recurrence))
    while True:
        t = first + k * recurrence
        if t >= end:
            break
        if t >= begin:
            out.append(t)
        k += 1
    return out


@dataclass
class EventSettings:
    on: bool = False
    event_times: list = field(default_factory=list)   # ka
    recurrence: float = 0.0                            # ka
    first_event: float = 0.0                           # ka
    shore_flow_depth: float = 5.0                      # m
    froude_number: float = 0.9
    inundation_distance: float = 600.0                 # m
    runup_height: float = 0.0                          # m above sea level
    source_depth: float = 10.0                         # m
    source_thickness: float = 0.1                      # m
    grain_density: float = 2650.0                      # kg/m3
    settling: str = 'dietrich'
    flow_surface: str = 'linear'                       # or 'friction'
    land_roughness: float = 0.0                        # Manning n (0: fit)
    wave_height: float = 0.0                           # m (0: fit)
    wave_period: float = 1200.0                        # s
    wave_count: float = 1.0                            # waves
    saturation: float = 0.02                           # volume share
    slope_effect: float = 5.0
    beach_width: float = 0.0                           # m
    beach_roughness: float = 0.0                       # Manning n
    bed_roughness: float = 0.0                         # Manning n
    shelf_distance: list = field(default_factory=list)  # m from the shore
    shelf_depth: list = field(default_factory=list)     # m below sea level
    bed_feedback: bool = False
    wave_capacity: str = 'suspension'                  # engelund_hansen
    land_erosion: bool = False
    floods: list = field(default_factory=list)

    def coastal(self):
        return bool(self.event_times) or self.recurrence > 0

    def times_between(self, begin, end):
        """Coastal event times t with begin <= t < end"""
        return _times(self.event_times, self.recurrence, self.first_event,
                      begin, end)


def read_events(r, root, cfg):
    """Read [highEnergyEvents] (r: config._Reader) into cfg.events"""
    v = root.find('highEnergyEvents')
    if v is None:
        return
    s = cfg.events
    s.on = True
    t = r.single(v, 'highEnergyEvents', _KEYS)
    if t.find('event_times') is not None:
        s.event_times = sorted(float(x) for x in
                               r.vector(t.find('event_times'), 'event_times'))
    for k in _KEYS[1:-8]:
        if t.find(k) is not None:
            setattr(s, k, float(r.number(t.find(k), k)))
    for k in ('shelf_distance', 'shelf_depth'):
        if t.find(k) is not None:
            setattr(s, k, [float(x) for x in r.vector(t.find(k), k)])
    if t.find('settling') is not None:
        name = r.string(t.find('settling'), 'settling').lower()
        if name not in SETTLING_NAMES:
            r.fail(t.find('settling'), 'settling must be one of: '
                   + ', '.join(SETTLING_NAMES))
        s.settling = name
    if t.find('flow_surface') is not None:
        name = r.string(t.find('flow_surface'), 'flow_surface').lower()
        if name not in FLOW_SURFACES:
            r.fail(t.find('flow_surface'), 'flow_surface must be one of: '
                   + ', '.join(FLOW_SURFACES))
        s.flow_surface = name
    if t.find('bed_feedback') is not None:
        s.bed_feedback = r.flag(t.find('bed_feedback'), 'bed_feedback')
    if t.find('wave_capacity') is not None:
        name = r.string(t.find('wave_capacity'), 'wave_capacity').lower()
        if name not in WAVE_CAPACITIES:
            r.fail(t.find('wave_capacity'), 'wave_capacity must be one of: '
                   + ', '.join(WAVE_CAPACITIES))
        s.wave_capacity = name
    if t.find('land_erosion') is not None:
        s.land_erosion = r.flag(t.find('land_erosion'), 'land_erosion')
    fv = t.find('flood')
    if fv is not None:
        items = fv.items if fv.is_array() else [fv]
        for i, it in enumerate(items):
            name = f'highEnergyEvents.flood {i + 1}'
            ft = r.table(it, name, _FLOOD_KEYS)
            f = FloodSettings()
            if ft.find('times') is not None:
                f.times = sorted(float(x) for x in
                                 r.vector(ft.find('times'), 'times'))
            if ft.find('transport') is not None:
                name = r.string(ft.find('transport'), 'transport').lower()
                if name not in TRANSPORTS:
                    r.fail(ft.find('transport'), 'transport must be one '
                           'of: ' + ', '.join(TRANSPORTS))
                f.transport = name
            if ft.find('keep_slope') is not None:
                f.keep_slope = r.flag(ft.find('keep_slope'), 'keep_slope')
            for k in _FLOOD_KEYS[1:]:
                if k in ('transport', 'keep_slope'):
                    continue
                if ft.find(k) is not None:
                    setattr(f, k, float(r.number(ft.find(k), k)))
            fb = []
            if not f.times and f.recurrence <= 0:
                fb.append('give times or a recurrence above 0')
            if f.peak_discharge <= 0 or f.duration <= 0:
                fb.append('peak_discharge and duration must be above 0')
            if f.transport_factor < 0 or f.plume_length < 0:
                fb.append('transport_factor and plume_length must be 0 or '
                          'more')
            if f.channel_width <= 0 or f.roughness <= 0:
                fb.append('channel_width and roughness must be above 0')
            if fb:
                r.fail(it, f'[[{name}]]: ' + '; '.join(fb))
            s.floods.append(f)
    bad = []
    if not s.coastal() and not s.floods:
        bad.append('give event_times or a recurrence above 0 (coastal '
                   'events), or [[highEnergyEvents.flood]]')
    if s.event_times and t.find('recurrence') is not None:
        bad.append('give event_times or recurrence, not both')
    if s.shore_flow_depth <= 0 or s.froude_number <= 0 or \
            s.inundation_distance <= 0:
        bad.append('shore_flow_depth, froude_number and inundation_distance '
                   'must be above 0')
    if s.land_roughness < 0:
        bad.append('land_roughness must be 0 or more')
    if s.wave_height < 0 or s.wave_period <= 0:
        bad.append('wave_height must be 0 or more, wave_period above 0')
    if s.wave_count < 1 or s.wave_count != int(s.wave_count):
        bad.append('wave_count must be a whole number, 1 or more')
    if not 0 < s.saturation < 0.65:
        bad.append('saturation must be above 0 and below 0.65')
    if s.slope_effect < 0:
        bad.append('slope_effect must be 0 or more')
    if len(s.shelf_distance) != len(s.shelf_depth):
        bad.append('shelf_distance and shelf_depth must have the same length')
    elif s.shelf_depth and (len(s.shelf_depth) < 2 or min(s.shelf_distance) < 0
                            or min(s.shelf_depth) < 0):
        bad.append('shelf_distance and shelf_depth need two or more points, '
                   'none below 0')
    if s.bed_roughness < 0:
        bad.append('bed_roughness must be 0 or more')
    if s.beach_roughness < 0:
        bad.append('beach_roughness must be 0 or more')
    if s.beach_width < 0:
        bad.append('beach_width must be 0 or more')
    if s.runup_height < 0:
        bad.append('runup_height must be 0 or more')
    if s.source_depth <= 0 or s.source_thickness < 0:
        bad.append('source_depth must be above 0, source_thickness 0 or '
                   'more')
    if s.grain_density <= 1000.0:
        bad.append('grain_density must be above 1000 kg/m3')
    if bad:
        r.fail(v, '[highEnergyEvents]: ' + '; '.join(bad))
