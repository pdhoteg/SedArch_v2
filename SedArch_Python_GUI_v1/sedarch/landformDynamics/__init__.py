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
"""landformDynamics: landscape-to-basin (source-to-sink) dynamics.

Rivers route the rain over the land surface by single flow direction,
incise it by a stream-power law solved implicitly (Braun and Willett
2013), carry the eroded sediment downstream, lay part of it down in lakes
and on low-gradient floodplains and deliver the rest to the sea, where it
is spread down the sea floor and diffused. Creep moves the ground on land
and under water. The module runs only when the run file has a
[landformDynamics] table; see docs/LANDFORM_DYNAMICS_ROADMAP.md.
"""
