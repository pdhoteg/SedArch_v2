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
"""paleoEnvironment: the environment of every node and what lives there.

Producer communities (carbonate-producing associations) grow from the
environment of each node as interacting populations (generalized
Lotka-Volterra equations: Bitzer and Salas 2001, 2002; Clavera-Gispert et
al. 2017), are harmed by lime mud and clastic input, and lay down their
own sediment and lime mud. The module runs only when the run file has a
[paleoEnvironment] table; see docs/PALEOENVIRONMENT_ROADMAP.md.
"""
