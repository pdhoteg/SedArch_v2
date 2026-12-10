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

No table: no events. The coastal events run when event_times or a
recurrence is given; the floods when [[highEnergyEvents.flood]] is given.
"""

from __future__ import annotations

from dataclasses import dataclass, field

SETTLING_NAMES = {'dietrich': 0, 'ferguson_church': 1}
_FLOOD_KEYS = ('times', 'recurrence', 'first_event', 'x', 'y',
               'peak_discharge', 'duration', 'transport_factor',
               'plume_length', 'channel_width', 'roughness')
_KEYS = ('event_times', 'recurrence', 'first_event', 'shore_flow_depth',
         'froude_number', 'inundation_distance', 'runup_height',
         'source_depth',
         'source_thickness', 'grain_density', 'settling', 'flood')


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
    for k in _KEYS[1:-2]:
        if t.find(k) is not None:
            setattr(s, k, float(r.number(t.find(k), k)))
    if t.find('settling') is not None:
        name = r.string(t.find('settling'), 'settling').lower()
        if name not in SETTLING_NAMES:
            r.fail(t.find('settling'), 'settling must be one of: '
                   + ', '.join(SETTLING_NAMES))
        s.settling = name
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
            for k in _FLOOD_KEYS[1:]:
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
    if s.runup_height < 0:
        bad.append('runup_height must be 0 or more')
    if s.source_depth <= 0 or s.source_thickness < 0:
        bad.append('source_depth must be above 0, source_thickness 0 or '
                   'more')
    if s.grain_density <= 1000.0:
        bad.append('grain_density must be above 1000 kg/m3')
    if bad:
        r.fail(v, '[highEnergyEvents]: ' + '; '.join(bad))
