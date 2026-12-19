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
"""High-energy events: tsunami, storm and flood deposits.

boulders    threshold flow speed of coastal boulders (Nandasena et al. 2011;
            Nott 2003 for comparison) and flow depths for given Froude
            numbers (after the critique of Cox et al. 2020)
sandsheet   suspended load of a steady flow, the sand sheet it leaves and
            the flow that left a given sheet (after Jaffe and Gelfenbaum
            2007), with the vertical grading of the sheet
advection   flow depth and speed from the largest moved grain and the inland
            reach of suspended sand (Moore et al. 2007)
physics     settling velocity, threshold of motion, eddy viscosity, roughness

Command line: python3 -m sedarch.highEnergyEvents <input.toml>
(see __main__.py for the input tables).
"""
