"""landformDynamics: landscape-to-basin (source-to-sink) dynamics.

Rivers route the rain over the land surface by single flow direction,
incise it by a stream-power law solved implicitly (Braun and Willett
2013), carry the eroded sediment downstream, lay part of it down in lakes
and on low-gradient floodplains and deliver the rest to the sea, where it
is spread down the sea floor and diffused. Creep moves the ground on land
and under water. The module runs only when the run file has a
[landformDynamics] table; see docs/LANDFORM_DYNAMICS_ROADMAP.md.
"""
