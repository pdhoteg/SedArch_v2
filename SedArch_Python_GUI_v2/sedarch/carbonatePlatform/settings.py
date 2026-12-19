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
  edges = "mirror"              # beyond the grid: "mirror" (reflected
                                #   about the edge node, as CarboCAT),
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
  colonise_by = "priority"      # an empty node goes to the first
                                #   factory that may take it, in a priority
                                #   that turns each move, or "production":
                                #   to the one that makes most there (2025
                                #   CarboCAT)
  covered_nodes = "survive"     # a held node on which transport laid
                                #   sediment since the last move keeps the
                                #   survival range ("survive") or must meet
                                #   the colonise range again ("recolonise",
                                #   the 2025 CarboCAT)
  settling_half_life = 0        # ka: > 0 turns the active layer on: what
                                #   the factories make and what breaks down
                                #   moves over the sea floor and settles
                                #   with this half-life (0: laid in place)
  breakdown_rate = 0            # m/ka of the platform's own sediment taken
                                #   back into the active layer from the top
                                #   of the deposit, under water
  reworked_above_sea = 0        # m above sea level that swash and tides
                                #   still reach: breakdown and the active
                                #   layer's transport work there too, and
                                #   the transport sees water this much
                                #   deeper (CarboKitten's intertidal zone)
  transport_solver = "exact"    # the active layer's sub-step: "exact"
                                #   (upwind flux, then source and settling
                                #   integrated exactly; never negative),
                                #   "euler" or "rk4" (the whole rate by
                                #   forward Euler or fourth-order
                                #   Runge-Kutta, CarboKitten's options;
                                #   negative values are kept, not clipped,
                                #   and reported)
  loose_in_depth = false        # the factories see the water depth above
                                #   the loose layer (and it takes up room),
                                #   not above the floor
  transport_substeps = 0        # 0: as many as the Courant number of 1/2
                                #   and the half-life need; n: always n
                                #   (the largest Courant number is
                                #   reported)
  supply_mixing = 0             # m2/s: mixing (tidal and wind dispersion)
                                #   that brings carbonate-saturated water
                                #   from the open sea onto the platform;
                                #   > 0 limits production by the supply.
                                #   Great Bahama Bank: 90-370 (water 150-
                                #   250 days old 67 km in; Broecker and
                                #   Takahashi 1966, x factor 2)
  supply_yield = 5.4e-5         # m of sediment that a metre of open-sea
                                #   water gives before it is used up:
                                #   54e-5 mol/l of CaCO3 at most as mud of
                                #   1 g CaCO3 per cm3 (Broecker and
                                #   Takahashi 1966; their rate and half-
                                #   time give 3.5e-5)
  open_sea_depth = 50           # m: water this deep is the open sea
  soil_sediment = 5             # class that exposed platform sediment is
                                #   altered to (a soil or calcrete)
  soil_rate = 0                 # m/ka of it altered on a dry node;
                                #   calcic soils: 0.001-0.004 (a stage IV
                                #   horizon 0.5-1 m thick in about 500 ka,
                                #   stage V 1-2 m; Machette 1985)
  soil_depth = 1                # m: down to this depth below the top
                                #   (0.5-2 m: stages IV-V, Machette 1985)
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
  downslope_transport = false   # a share of what each held node makes
                                #   (transport_fraction) goes down the
                                #   slope as one flow to the lowest
                                #   neighbour (CarboCATLite, steepest
                                #   slope); needs settling_half_life = 0
                                #   and no onshore_transport
  downslope_keep = 0.5          # share a flow lays where the slope is
                                #   under its transport_gradient
  downslope_stop = 0.01         # m: a thinner flow is laid where it is
  shed_excess = false           # with cross_platform_transport: what the
                                #   factories make beyond the room under
                                #   sea level is carried away in full
                                #   (a bank kept at sea level sheds its
                                #   production; Broecker and Takahashi
                                #   1966) instead of being dropped
  cross_platform_transport = false  # a share of what each node makes
                                #   (transport_fraction) is entrained by a
                                #   current and the slope and carried in
                                #   suspension, as bedload or as gravity
                                #   flows (Masiero et al. 2020, the 2025
                                #   CarboCAT; Burgess et al. 2019); needs
                                #   settling_half_life = 0, no other
                                #   transport and a grain_size for each
                                #   carried factory; uses flow_stress and
                                #   flow_stress_depth, as
                                #   flow_stress tanh(e^(-w / depth)) (2025
                                #   CarboCAT: 20 Pa, 1000 m)
  current_azimuth = 0           # degrees the current goes to (0 = +y,
  current_azimuth_spread = 0    #   90 = +x), with a normal spread drawn
                                #   each step (degrees)
  current_depth_limit = 10      # m: no current deeper (2025 CarboCAT)
  current_field = false         # the current is the depth-averaged flow
                                #   v of [paleoEnvironment.water] at each
                                #   node, bed stress rho_w drag_coefficient
                                #   |v| v, at every depth (in place of
                                #   flow_stress, flow_stress_depth,
                                #   current_azimuth, its spread and
                                #   current_depth_limit)
  drag_coefficient = 0.0025     # of the bed (Green and McCave 1995)
  shields_threshold = 0         # above 0: the critical stress of the
                                #   grains is shields_threshold drho g D
                                #   (carbonate sand 0.018-0.027, Prager et
                                #   al. 1996), the slope stress scaled by
                                #   shields_threshold / sin(repose_angle)
  settling_from_grain_size = false  # grains settle at their own speed
                                #   (Ferguson and Church 2004): in
                                #   suspension where the shear velocity
                                #   beats it (Bagnold 1966), each cell lays
                                #   1 - exp(-w_s (1 - u / u_c) L / (W u))
                                #   of the load (in place of
                                #   suspension_grain_size and
                                #   suspension_settle)
  suspension_grain_size = 0.00003  # m: finer grains go in suspension
  entrain_min_thickness = 0.01  # m: thinner loads are not entrained
  suspension_settle = 0.3       # share of a suspended load laid in each
                                #   cell of still water
  flow_stop_thickness = 0.1     # m: a thinner suspended load or gravity
                                #   flow front lays all (2025 CarboCAT)
  gravity_concentration = 0.07  # sediment concentration of gravity flows
  gravity_concentration_limit = 0.1  # above it high-concentration flows
  gravity_stop_speed = 3.0      # m/s: slower flows spread as a lobe
  gravity_dispersion = 10       # flow radiation factor of the lobe
  gravity_deposit_share = 0.3   # share laid in each lobe cell, growing by
  gravity_deposit_growth = 0    #   this each front step (Burgess et al.
                                #   2019, Table 1 and eq. 9)
  gravity_flow_thickness = 0    # m: above 0 a load goes down as many
                                #   flows at most this thick, each
                                #   carrying thickness x concentration /
                                #   (1 - gravity_deposit_porosity) of
                                #   sediment as laid; 0: one flow per
                                #   load and node, as thick as the load
  gravity_deposit_porosity = 0.5  # of the beds the flows lay
  platform_trajectory = false   # the platform top each step (water
                                #   shallower than where the deepest
                                #   factory makes platform_top_rate), its
                                #   largest connected area and centroid in
                                #   carbonate_platform_top.csv, and the
                                #   backstepping time, distance and metric
                                #   in the log (2025 CarboCAT)
  platform_top_rate = 0.1       # m/ka (2025 CarboCAT: 100 m/My)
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
  depth_table = [[0, 1], [20, 0.5], [60, 0]]  # profile "table": [m, factor]
                                #   on max_rate, linear between, flat beyond
  production_curve = [[0, 1]]   # [ka, factor] on this factory (optional;
                                #   times the platform's production_curve)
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
                                #   or is laid as by the onshore or
                                #   downslope transport (default: sediment)
  breaks_down_to = "factory2"   # the factory whose loose sediment what
                                #   breaks down from this one's deposit
                                #   joins (default: its own), e.g. reef
                                #   framework to the rubble it sheds
  breaks_down_share = 1         # share of it that goes there; the rest
                                #   stays its own
  abandon_below = 0             # m/ka: a held node under water whose
                                #   community would make less (its rate at
                                #   the depth times its factors, not capped
                                #   by the room) empties after the step
                                #   (0: never); platforms keep growing at
                                #   0.01-0.1 m/ka, the slowest long-lived
                                #   ones 0.03-0.045 (Schlager 1981)
  clastic_tolerance = 0         # m/ka of siliciclastic accumulation at
                                #   which it stops making; it makes
                                #   1 - rate / tolerance of its rate below
                                #   (0: no effect); the measured coral
                                #   limits (over 10 mg cm-2 d-1 harms
                                #   reefs; Rogers 1990, Fabricius 2005) are
                                #   gross trap rates with resuspension, not
                                #   net accumulation: no measured value
  suspended_sediment_response = [[0, 1], [10, 1], [50, 0]]
                                # water quality (needs [paleoEnvironment]
  temperature_response = [[16, 0], [18, 1], [30, 1], [34, 0]]
  salinity_response = [[30, 0], [32, 1], [40, 1], [45, 0]]
  nutrient_response = [[0, 1], [1, 0.5]]
                                #   with that field): [value, factor] on
                                #   this factory's production, linear
                                #   between, flat beyond; suspended
                                #   sediment in mg/L (ENV_SUSPENDED),
                                #   temperature in degrees C, salinity and
                                #   nutrients in the units given there;
                                #   the factors multiply (default: none)
  slope_transport = 0           # m/ka: speed down the sea floor per unit
                                #   slope of its sediment in the active layer
  drift_speed = 0               # m/ka: wave drift A e^(-k w) tanh(k w)
  drift_decay = 0.1             #   at water depth w, k (1/m)
  drift_direction = "up_slope"  #   towards the shallows, or the azimuth
                                #   (degrees, 0 = +y, 90 = +x) it goes to
  drift_fields = [[45, 20, 0.1]]  # further wave fields [azimuth (deg),
                                #   speed (m/ka), decay (1/m)]: their drifts
                                #   add to the one above as vectors
  transport_fraction = 0        # share of what it makes that the onshore
                                #   or downslope transport may carry
                                #   (Masiero et al. 2020; Xi and Burgess
                                #   2022: 0.5; Burgess 2013: 0.75, 0.25)
  transport_gradient = 0        # m/m: a downslope flow goes on where
                                #   the slope is above it
  start_drop = 0                # m: and starts where the drop to the
                                #   lowest neighbour is above it
                                #   (CarboCATLite uses its gradient
                                #   times the cell side in km for both)
  carry_on_chance = 0           # downslope: chance at each try that a
                                #   flow goes on whatever the slope
  grain_size = 0.0005           # m: with repose_angle, the entrainment
  repose_angle = 30             #   threshold drho g D sin(angle) (Warrlich
                                #   et al. 2002, eq. 20) that the slope and
                                #   flow stresses must pass; no grain_size:
                                #   no threshold
  textures_shallow = [0.7, 0.3, 0, 0, 0, 0]  # [carbonatePlatform.seismic]:
  textures_mid = [0.4, 0.3, 0.3, 0, 0, 0]    #   shares of boundstone,
  textures_deep = [0, 0, 0.5, 0.5, 0, 0]     #   grainstone, packstone,
                                #   wackestone, mudstone and argillaceous
                                #   carbonate it lays in shallow, mid and
                                #   deep water (Li and AlKawai 2026, Table
                                #   2; here their euphotic factory)
[carbonatePlatform.seismic]     # one section of the deposit to seismic (Li
                                #   and AlKawai 2026; defaults: their
                                #   Tables 3-5 and base case; seismic.py)
  section_row = 25              # iy of the dip section (default: the
                                #   centre row)
  start_time = 0                # ka: the record starts with the step that
                                #   begins here; what lies below is the
                                #   basement (default: the start of the run)
  trace_spacing = 25            # m
  depth_step = 1                # m of the earth model's cells
  fair_weather_wave_base = 10   # m: the shallow / mid / deep classes of
  storm_wave_base = 40          #   the textures, logistic steps of width
  class_width = 3               #   class_width (m)
  surface_porosity = [0.40, 0.45, 0.55, 0.65, 0.70, 0.65]  # by texture
  porosity_decay = [0.10, 0.25, 0.40, 0.50, 0.55, 0.60]    # 1/km, Athy
  interparticle_share = [0.58, 0.88, 0.91, 0.95, 0.95, 0.90]  # shares of
  stiff_share = [0.40, 0.10, 0.05, 0, 0, 0]  # the porosity by pore type
  crack_share = [0.02, 0.02, 0.04, 0.05, 0.05, 0.10]  #   and texture
  pore_aspect_ratios = [0.15, 0.8, 0.02]  # interparticle, stiff, crack
  medium_steps = 20             # Runge-Kutta steps of the effective medium
  meteoric_zone = 20            # m below an exposed surface
  meteoric_time = 20            # ka: exposure m = t / (t + this); 0: no
  mouldic_gain = 0.06           #   meteoric diagenesis; porosity gained
  cement_loss = 0.08            #   (stiff) and lost (interparticle) at m = 1
  burial_cement_depth = 1000    # m: interparticle porosity x exp(-rate x
  burial_cement_rate = 0.3      #   (z - depth)), rate in 1/km; 0: none
  dolomite_zone = 0             # m under the platform top that is
  dolomite_share = 0.8          #   dolomitised (share of the minerals),
  dolomite_gain = 0.02          #   porosity gained; 0: none
  leaching_zone = 0             # m under the platform top leached, stiff
  leaching_gain = 0.04          #   porosity gained; 0: none
  clay_share = 0.3              # clay in argillaceous carbonate
  calcite = [76.8, 32.0, 2.71]  # K (GPa), shear modulus (GPa), density
  dolomite = [94.9, 45.0, 2.87] #   (g/cm3)
  clay = [21.0, 7.0, 2.58]
  brine = [2.8, 0, 1.05]
  gas = [0.08, 0, 0.25]
  gas_column = 0                # m under the platform top holding gas at
  gas_saturation = 0            #   this saturation; 0: brine only
  water_depth = 100             # m of sea over the overburden
  overburden = 2000             # m of clastics over the platform top
  clastic_velocity = 1600       # m/s at the sea floor, rising by
  clastic_gradient = 0.55       #   this per m of burial, at most
  clastic_max_velocity = 3400   #   this (Gardner density, Castagna Vs)
  basement = [5800, 3200, 2.65] # Vp, Vs (m/s), density (g/cm3)
  basement_thickness = 200      # m of basement in the model
  frequency = 30                # Hz of the zero-phase Ricker
  sample_interval = 2           # ms
  fine_interval = 0.1           # ms of the spikes before resampling
  max_dip = 45                  # degrees imaged by the point spread
  psf_window = 400              # m of the depth windows (half overlap)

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
COLONISE_BY = ('priority', 'production')
COVERED_NODES = ('survive', 'recolonise')
SOLVERS = ('exact', 'euler', 'rk4')
PROFILES = ('light', 'bell', 'table')
ONSHORE = ('none', 'straight', 'refracted')
LANDWARD = ('north', 'south', 'east', 'west')
DRHO = 1685.0   # kg/m3: calcite (2710) less sea water (1025)

_KEYS = ('insolation', 'insolation_curve', 'cellular_every', 'random_seed',
         'survive', 'colonise', 'edges', 'factory', 'on_exposure',
         'neighbour_depth_limit', 'production_curve', 'occupancy',
         'colonise_by', 'covered_nodes',
         'settling_half_life', 'breakdown_rate', 'reworked_above_sea',
         'transport_solver', 'transport_substeps', 'loose_in_depth',
         'supply_mixing', 'supply_yield', 'open_sea_depth',
         'soil_sediment', 'soil_rate', 'soil_depth',
         'statistics',
         'statistics_node', 'statistics_threshold', 'exposure_at',
         'statistics_shuffles', 'shallowest_production', 'tidal_range',
         'onshore_transport', 'onshore_direction', 'wave_length',
         'refraction_sensitivity', 'deposit_depth', 'flow_stress',
         'flow_stress_depth', 'seismic', 'downslope_transport',
         'downslope_keep', 'downslope_stop', 'cross_platform_transport',
         'shed_excess',
         'current_azimuth', 'current_azimuth_spread', 'current_depth_limit',
         'current_field', 'drag_coefficient', 'shields_threshold',
         'settling_from_grain_size',
         'suspension_grain_size', 'entrain_min_thickness',
         'suspension_settle', 'flow_stop_thickness', 'gravity_concentration',
         'gravity_concentration_limit', 'gravity_stop_speed',
         'gravity_dispersion', 'gravity_deposit_share',
         'gravity_deposit_growth', 'gravity_flow_thickness',
         'gravity_deposit_porosity', 'platform_trajectory',
         'platform_top_rate')
_FACTORY_KEYS = ('name', 'sediment', 'max_rate', 'extinction', 'saturation',
                 'cellular', 'pelagic', 'profile', 'peak_depth', 'width',
                 'depth_table', 'production_curve',
                 'sharpness', 'survive', 'colonise', 'reach', 'max_depth',
                 'neighbour_production', 'wave_energy',
                 'wave_energy_optimum', 'transported_sediment',
                 'slope_transport', 'drift_speed', 'drift_decay',
                 'drift_direction', 'drift_fields', 'transport_fraction',
                 'grain_size',
                 'repose_angle', 'transport_gradient', 'carry_on_chance',
                 'start_drop', 'textures_shallow', 'textures_mid',
                 'textures_deep', 'breaks_down_to', 'breaks_down_share',
                 'abandon_below', 'clastic_tolerance') + \
    tuple(f'{k}_response' for k in ('suspended_sediment', 'temperature',
                                    'salinity', 'nutrient'))
# water-quality response key: (map, scale from the map to the table's unit)
WATER_QUALITY = {'suspended_sediment': ('ENV_SUSPENDED', 1000.0),  # mg/L
                 'temperature': ('ENV_TEMPERATURE', 1.0),
                 'salinity': ('ENV_SALINITY', 1.0),
                 'nutrient': ('ENV_NUTRIENTS', 1.0)}
_SEISMIC_NUMBERS = {   # key: (default, least, above the least only)
    'trace_spacing': (25.0, 0.0, True), 'depth_step': (1.0, 0.0, True),
    'fair_weather_wave_base': (10.0, 0.0, False),
    'storm_wave_base': (40.0, 0.0, False), 'class_width': (3.0, 0.0, True),
    'medium_steps': (20, 1, False), 'meteoric_zone': (20.0, 0.0, False),
    'meteoric_time': (20.0, 0.0, False), 'mouldic_gain': (0.06, 0.0, False),
    'cement_loss': (0.08, 0.0, False),
    'burial_cement_depth': (1000.0, 0.0, False),
    'burial_cement_rate': (0.3, 0.0, False),
    'dolomite_zone': (0.0, 0.0, False), 'dolomite_share': (0.8, 0.0, False),
    'dolomite_gain': (0.02, 0.0, False), 'leaching_zone': (0.0, 0.0, False),
    'leaching_gain': (0.04, 0.0, False), 'clay_share': (0.3, 0.0, False),
    'gas_column': (0.0, 0.0, False), 'gas_saturation': (0.0, 0.0, False),
    'water_depth': (100.0, 0.0, False), 'overburden': (2000.0, 0.0, False),
    'clastic_velocity': (1600.0, 0.0, True),
    'clastic_gradient': (0.55, 0.0, False),
    'clastic_max_velocity': (3400.0, 0.0, True),
    'basement_thickness': (200.0, 0.0, True),
    'frequency': (30.0, 0.0, True), 'sample_interval': (2.0, 0.0, True),
    'fine_interval': (0.1, 0.0, True), 'max_dip': (45.0, 0.0, True),
    'psf_window': (400.0, 0.0, True)}
_SEISMIC_VECTORS = {   # key: default (Li and AlKawai 2026, Tables 3-4)
    'surface_porosity': (0.40, 0.45, 0.55, 0.65, 0.70, 0.65),
    'porosity_decay': (0.10, 0.25, 0.40, 0.50, 0.55, 0.60),
    'interparticle_share': (0.58, 0.88, 0.91, 0.95, 0.95, 0.90),
    'stiff_share': (0.40, 0.10, 0.05, 0.0, 0.0, 0.0),
    'crack_share': (0.02, 0.02, 0.04, 0.05, 0.05, 0.10),
    'pore_aspect_ratios': (0.15, 0.8, 0.02),
    'calcite': (76.8, 32.0, 2.71), 'dolomite': (94.9, 45.0, 2.87),
    'clay': (21.0, 7.0, 2.58), 'brine': (2.8, 0.0, 1.05),
    'gas': (0.08, 0.0, 0.25), 'basement': (5800.0, 3200.0, 2.65)}
_SEISMIC_KEYS = ('section_row', 'start_time') + tuple(_SEISMIC_NUMBERS) + \
    tuple(_SEISMIC_VECTORS)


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
    depth_table: np.ndarray | None = None       # (k, 2) m, factor
    production_curve: np.ndarray | None = None  # complex: ka + i factor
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
    breaks_down_to: str | None = None   # factory name; None: itself
    breaks_down_share: float = 1.0
    abandon_below: float = 0.0      # m/ka; 0: never
    clastic_tolerance: float = 0.0  # m/ka; 0: no effect
    slope_transport: float = 0.0    # m/ka per unit slope
    drift_speed: float = 0.0        # m/ka
    drift_decay: float = 0.1        # 1/m
    drift_direction: object = 'up_slope'   # or azimuth (degrees)
    drift_fields: np.ndarray | None = None  # (n, 3) azimuth, speed, decay
    transport_fraction: float = 0.0
    grain_size: float | None = None  # m
    repose_angle: float = 30.0       # degrees
    transport_gradient: float = 0.0  # m/m (downslope)
    carry_on_chance: float = 0.0     # (downslope)
    start_drop: float = 0.0          # m (downslope)
    textures: tuple | None = None    # (shallow, mid, deep) of 6 shares
    water_quality: dict = field(default_factory=dict)  # key: (k, 2) table


@dataclass
class SeismicSettings:
    on: bool = False
    section_row: int | None = None   # None: the centre row
    start_time: float | None = None  # ka; None: the start of the run
    values: dict = field(default_factory=dict)

    def __getattr__(self, k):
        v = self.__dict__.get('values', {})
        if k in v:
            return v[k]
        if k in _SEISMIC_NUMBERS:
            return _SEISMIC_NUMBERS[k][0]
        if k in _SEISMIC_VECTORS:
            return _SEISMIC_VECTORS[k]
        raise AttributeError(k)

    @property
    def pore_shares(self):
        return [list(a) for a in zip(self.interparticle_share,
                                     self.stiff_share, self.crack_share)]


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
    colonise_by: str = 'priority'
    covered_nodes: str = 'survive'
    settling_half_life: float = 0.0   # ka; 0: no active layer
    transport_solver: str = 'exact'
    transport_substeps: int = 0       # 0: adaptive
    loose_in_depth: bool = False
    breakdown_rate: float = 0.0       # m/ka
    reworked_above_sea: float = 0.0   # m
    supply_mixing: float = 0.0        # m2/s; 0: unlimited supply
    supply_yield: float = 5.4e-5      # m of sediment per m of water
    open_sea_depth: float = 50.0      # m
    soil_sediment: int | None = None  # class; None: no soil
    soil_rate: float = 0.0            # m/ka
    soil_depth: float = 1.0           # m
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
    downslope_transport: bool = False
    downslope_keep: float = 0.5
    downslope_stop: float = 0.01           # m
    cross_platform_transport: bool = False
    shed_excess: bool = False
    current_azimuth: float = 0.0           # degrees
    current_azimuth_spread: float = 0.0    # degrees
    current_depth_limit: float = 10.0      # m
    current_field: bool = False
    drag_coefficient: float = 0.0025
    shields_threshold: float = 0.0
    settling_from_grain_size: bool = False
    suspension_grain_size: float = 0.00003  # m
    entrain_min_thickness: float = 0.01    # m
    suspension_settle: float = 0.3
    flow_stop_thickness: float = 0.1       # m
    gravity_concentration: float = 0.07
    gravity_concentration_limit: float = 0.1
    gravity_stop_speed: float = 3.0        # m/s
    gravity_dispersion: float = 10.0
    gravity_deposit_share: float = 0.3
    gravity_deposit_growth: float = 0.0
    gravity_flow_thickness: float = 0.0    # m
    gravity_deposit_porosity: float = 0.5
    platform_trajectory: bool = False
    platform_top_rate: float = 0.1         # m/ka
    seismic: SeismicSettings = field(default_factory=SeismicSettings)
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
    _choice(r, t, 'colonise_by', COLONISE_BY, s)
    _choice(r, t, 'covered_nodes', COVERED_NODES, s)
    _choice(r, t, 'transport_solver', SOLVERS, s)
    if t.find('loose_in_depth') is not None:
        s.loose_in_depth = r.flag(t.find('loose_in_depth'), 'loose_in_depth')
    x = t.find('transport_substeps')
    if x is not None:
        a = float(r.number(x, 'transport_substeps'))
        if a != int(a) or a < 0:
            r.fail(x, 'transport_substeps must be 0 (as needed) or a '
                   'whole number of sub-steps')
        s.transport_substeps = int(a)
    for k in ('settling_half_life', 'breakdown_rate', 'reworked_above_sea',
              'supply_mixing', 'soil_rate'):
        x = t.find(k)
        if x is not None:
            setattr(s, k, float(r.number(x, k)))
            if getattr(s, k) < 0:
                r.fail(x, f'{k} must be 0 or more')
    for k in ('supply_yield', 'open_sea_depth', 'soil_depth'):
        x = t.find(k)
        if x is not None:
            setattr(s, k, float(r.number(x, k)))
            if getattr(s, k) <= 0:
                r.fail(x, f'{k} must be above 0')
    x = t.find('soil_sediment')
    if x is not None:
        a = float(r.number(x, 'soil_sediment'))
        if a != int(a) or a < 1:
            r.fail(x, 'soil_sediment must be a sediment class (from 1)')
        s.soil_sediment = int(a)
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
        n = float(r.number(x, 'statistics_shuffles'))
        if n < 0 or n != int(n):
            r.fail(x, 'statistics_shuffles must be a whole number, 0 or '
                      'more')
        s.statistics_shuffles = int(n)
    _choice(r, t, 'onshore_transport', ONSHORE, s)
    if t.find('downslope_transport') is not None:
        s.downslope_transport = r.flag(t.find('downslope_transport'),
                                       'downslope_transport')
    x = t.find('downslope_keep')
    if x is not None:
        s.downslope_keep = float(r.number(x, 'downslope_keep'))
        if not 0 < s.downslope_keep <= 1:
            r.fail(x, 'downslope_keep must be above 0 and at most 1')
    x = t.find('downslope_stop')
    if x is not None:
        s.downslope_stop = float(r.number(x, 'downslope_stop'))
        if s.downslope_stop < 0:
            r.fail(x, 'downslope_stop must be 0 or more')
    if t.find('platform_trajectory') is not None:
        s.platform_trajectory = r.flag(t.find('platform_trajectory'),
                                       'platform_trajectory')
    x = t.find('platform_top_rate')
    if x is not None:
        s.platform_top_rate = float(r.number(x, 'platform_top_rate'))
        if s.platform_top_rate <= 0:
            r.fail(x, 'platform_top_rate must be above 0')
    if t.find('cross_platform_transport') is not None:
        s.cross_platform_transport = r.flag(
            t.find('cross_platform_transport'), 'cross_platform_transport')
    for k in ('current_field', 'settling_from_grain_size', 'shed_excess'):
        if t.find(k) is not None:
            setattr(s, k, r.flag(t.find(k), k))
    for k, lo, hi, open_lo in (
            ('drag_coefficient', 0.0, 1.0, True),
            ('shields_threshold', 0.0, 1.0, False),
            ('current_azimuth', -360.0, 360.0, False),
            ('current_azimuth_spread', 0.0, 180.0, False),
            ('current_depth_limit', 0.0, 1e9, True),
            ('suspension_grain_size', 0.0, 1.0, False),
            ('entrain_min_thickness', 0.0, 1e9, False),
            ('suspension_settle', 0.0, 1.0, True),
            ('flow_stop_thickness', 0.0, 1e9, False),
            ('gravity_concentration', 0.0, 1.0, True),
            ('gravity_concentration_limit', 0.0, 1.0, False),
            ('gravity_stop_speed', 0.0, 1e9, False),
            ('gravity_dispersion', 0.0, 1e3, True),
            ('gravity_deposit_share', 0.0, 1.0, True),
            ('gravity_deposit_growth', -1.0, 1.0, False),
            ('gravity_flow_thickness', 0.0, 1e9, False),
            ('gravity_deposit_porosity', 0.0, 0.95, False)):
        x = t.find(k)
        if x is not None:
            q = float(r.number(x, k))
            if q < lo or q > hi or (open_lo and q <= lo):
                r.fail(x, f'{k} must be {"above" if open_lo else "at least"} '
                          f'{lo:g} and at most {hi:g}')
            setattr(s, k, q)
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
                  'transport_fraction', 'grain_size', 'repose_angle',
                  'transport_gradient', 'carry_on_chance', 'start_drop',
                  'breaks_down_share', 'abandon_below',
                  'clastic_tolerance'):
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
        if not 0 <= f.breaks_down_share <= 1 or f.abandon_below < 0:
            r.fail(it, f'[[{name}]]: breaks_down_share must be from 0 to 1, '
                   'abandon_below 0 or more')
        if f.clastic_tolerance < 0:
            r.fail(it, f'[[{name}]]: clastic_tolerance must be 0 or more')
        if f.abandon_below > 0 and not f.cellular:
            r.fail(it, f'[[{name}]]: abandon_below needs a cellular factory')
        if ft.find('breaks_down_to') is not None:
            f.breaks_down_to = r.string(ft.find('breaks_down_to'),
                                        'breaks_down_to')
        if not 0 <= f.carry_on_chance < 1 or f.transport_gradient < 0 \
                or f.start_drop < 0:
            r.fail(it, f'[[{name}]]: carry_on_chance must be from 0 to below '
                   '1, transport_gradient and start_drop 0 or more')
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
        x = ft.find('drift_fields')
        if x is not None:
            m = np.asarray(r.matrix(x, 'drift_fields', 3), np.float64).T
            if m.shape[1] != 3 or np.any(m[:, 1] < 0) or \
                    np.any(m[:, 2] <= 0):
                r.fail(x, 'drift_fields: rows of [azimuth, speed, decay], '
                       'speed 0 or more, decay above 0')
            f.drift_fields = m
        x = ft.find('transported_sediment')
        if x is not None:
            a = float(r.number(x, 'transported_sediment'))
            if a != int(a) or a < 1:
                r.fail(x, 'transported_sediment must be a sediment number')
            f.transported_sediment = int(a)
        _choice(r, ft, 'profile', PROFILES, f)
        if f.profile != 'light' and f.pelagic:
            r.fail(it, f'[[{name}]]: a pelagic factory needs the light '
                   'profile')
        x = ft.find('depth_table')
        if x is not None:
            c = r.curve(x, 'depth_table')
            d = np.asarray(c.real, np.float64)
            g = np.asarray(c.imag, np.float64)
            if len(d) < 2 or np.any(d < 0) or np.any(np.diff(d) <= 0) or \
                    np.any(g < 0):
                r.fail(x, 'depth_table: two or more [depth, factor], depths '
                       'from 0 increasing, factors 0 or more')
            f.depth_table = np.column_stack([d, g])
        for k in WATER_QUALITY:
            x = ft.find(k + '_response')
            if x is None:
                continue
            c = r.curve(x, k + '_response')
            if len(c) < 2 or np.any(np.diff(c.real) <= 0) or \
                    np.any(c.imag < 0):
                r.fail(x, f'{k}_response: two or more [value, factor], '
                       'values increasing, factors 0 or more')
            f.water_quality[k] = np.column_stack(
                [np.asarray(c.real, np.float64),
                 np.asarray(c.imag, np.float64)])
        if (f.profile == 'table') != (f.depth_table is not None):
            r.fail(it, f'[[{name}]]: profile = "table" and depth_table go '
                   'together')
        x = ft.find('production_curve')
        if x is not None:
            c = r.curve(x, 'production_curve')
            if np.any(c.imag < 0) or np.any(np.diff(c.real) <= 0):
                r.fail(x, 'production_curve: times must increase and '
                       'factors be 0 or more')
            f.production_curve = c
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
        tx = []
        for k in ('textures_shallow', 'textures_mid', 'textures_deep'):
            x = ft.find(k)
            if x is not None:
                a = [float(b) for b in r.vector(x, k)]
                if len(a) != 6 or min(a) < 0 or abs(sum(a) - 1) > 1e-6:
                    r.fail(x, f'{k} must be 6 shares (boundstone, '
                           'grainstone, packstone, wackestone, mudstone, '
                           'argillaceous), 0 or more, adding up to 1')
                tx.append(tuple(a))
        if tx and len(tx) != 3:
            r.fail(it, f'[[{name}]]: give textures_shallow, textures_mid '
                   'and textures_deep together')
        f.textures = tuple(tx) if tx else None
        s.factories.append(f)
    if sum(f.cellular for f in s.factories) > 120:
        r.fail(v, '[carbonatePlatform]: at most 120 cellular factories')
    if s.occupancy == 'wave_energy' and any(
            f.cellular and f.wave_energy_optimum is None
            for f in s.factories):
        r.fail(v, '[carbonatePlatform]: occupancy = "wave_energy" needs a '
               'wave_energy_optimum for every cellular factory')
    onshore = s.onshore_transport != 'none'
    down = s.downslope_transport
    low = [f.name.lower() for f in s.factories]
    for f in s.factories:
        if f.breaks_down_to is not None:
            if f.breaks_down_to.lower() not in low:
                r.fail(v, f'[carbonatePlatform]: {f.name} breaks_down_to '
                       f'{f.breaks_down_to}: no factory of that name')
            f.breaks_down_to = s.factories[
                low.index(f.breaks_down_to.lower())].name
    if s.soil_rate > 0 and s.soil_sediment is None:
        r.fail(v, '[carbonatePlatform]: soil_rate needs soil_sediment')
    if s.soil_sediment is not None and any(
            s.soil_sediment in (f.sediment, f.transported_sediment)
            for f in s.factories):
        r.fail(v, f'[carbonatePlatform]: soil_sediment {s.soil_sediment} is '
               'laid by a factory; give the soil a class of its own')
    if s.settling_half_life <= 0 and (s.transport_solver != 'exact' or
                                      s.transport_substeps > 0 or
                                      s.loose_in_depth):
        r.fail(t, 'transport_solver, transport_substeps and loose_in_depth '
               'need the active layer (settling_half_life > 0)')
    if s.settling_half_life <= 0 and s.reworked_above_sea > 0:
        r.fail(v, '[carbonatePlatform]: reworked_above_sea needs the active '
               'layer (settling_half_life > 0)')
    if (s.settling_half_life <= 0 or s.breakdown_rate <= 0) and any(
            f.breaks_down_to is not None or f.breaks_down_share != 1
            for f in s.factories):
        r.fail(v, '[carbonatePlatform]: breaks_down_to and '
               'breaks_down_share need the active layer with breakdown '
               '(settling_half_life and breakdown_rate above 0)')
    if s.settling_half_life <= 0 and (s.breakdown_rate > 0 or any(
            f.slope_transport > 0 or f.drift_speed > 0
            or f.drift_fields is not None
            or (f.transported_sediment is not None and not onshore
                and not down and not s.cross_platform_transport)
            for f in s.factories)):
        r.fail(v, '[carbonatePlatform]: breakdown_rate, slope_transport, '
               'drift_speed, drift_fields and transported_sediment need '
               'the active '
               'layer (settling_half_life > 0)')
    if onshore and s.settling_half_life > 0:
        r.fail(v, '[carbonatePlatform]: onshore_transport needs '
               'settling_half_life = 0 (no active layer)')
    if onshore and not any(f.transport_fraction > 0 for f in s.factories):
        r.fail(v, '[carbonatePlatform]: onshore_transport needs a factory '
               'with transport_fraction above 0')
    if down and (onshore or s.settling_half_life > 0):
        r.fail(v, '[carbonatePlatform]: downslope_transport needs '
               'settling_half_life = 0 and onshore_transport = "none"')
    if down and not any(f.transport_fraction > 0 and f.cellular
                        for f in s.factories):
        r.fail(v, '[carbonatePlatform]: downslope_transport needs a '
               'cellular factory with transport_fraction above 0')
    if s.cross_platform_transport and (onshore or down
                                       or s.settling_half_life > 0):
        r.fail(v, '[carbonatePlatform]: cross_platform_transport needs '
               'settling_half_life = 0, onshore_transport = "none" and '
               'downslope_transport = false')
    if s.gravity_flow_thickness > 0 and not s.cross_platform_transport:
        r.fail(v, '[carbonatePlatform]: gravity_flow_thickness needs '
               'cross_platform_transport')
    if s.shed_excess and not s.cross_platform_transport:
        r.fail(v, '[carbonatePlatform]: shed_excess needs '
               'cross_platform_transport')
    if (s.current_field or s.shields_threshold > 0 or
            s.settling_from_grain_size) and not s.cross_platform_transport:
        r.fail(v, '[carbonatePlatform]: current_field, shields_threshold '
               'and settling_from_grain_size need cross_platform_transport')
    if s.current_field and cfg.environment.water is None:
        r.fail(v, '[carbonatePlatform]: current_field needs '
               '[paleoEnvironment.water]')
    if s.cross_platform_transport and not any(
            f.transport_fraction > 0 for f in s.factories):
        r.fail(v, '[carbonatePlatform]: cross_platform_transport needs a '
               'factory with transport_fraction above 0')
    if s.cross_platform_transport and any(
            f.transport_fraction > 0 and f.grain_size is None
            for f in s.factories):
        r.fail(v, '[carbonatePlatform]: cross_platform_transport needs a '
               'grain_size for each factory with transport_fraction above 0')
    x = t.find('seismic')
    if x is not None:
        _read_seismic(r, x, s)
    for f in s.factories:
        if f.transported_sediment is None:
            f.transported_sediment = f.sediment
        if f.survive is None:
            f.survive = s.survive
        if f.colonise is None:
            f.colonise = s.colonise


def _read_seismic(r, v, s):
    q = s.seismic
    q.on = True
    t = r.single(v, 'carbonatePlatform.seismic', _SEISMIC_KEYS)
    x = t.find('section_row')
    if x is not None:
        a = float(r.number(x, 'section_row'))
        if a != int(a) or a < 0:
            r.fail(x, 'section_row must be a node number (iy, from 0)')
        q.section_row = int(a)
    x = t.find('start_time')
    if x is not None:
        q.start_time = float(r.number(x, 'start_time'))
    for k, (_, lo, strict) in _SEISMIC_NUMBERS.items():
        x = t.find(k)
        if x is None:
            continue
        a = float(r.number(x, k))
        if (a <= lo) if strict else (a < lo):
            r.fail(x, f'{k} must be ' + ('above ' if strict else '') +
                   (f'{lo:g} or more' if not strict else f'{lo:g}'))
        if k == 'medium_steps':
            if a != int(a):
                r.fail(x, 'medium_steps must be a whole number')
            a = int(a)
        q.values[k] = a
    for k, d in _SEISMIC_VECTORS.items():
        x = t.find(k)
        if x is None:
            continue
        a = tuple(float(b) for b in r.vector(x, k))
        if len(a) != len(d) or min(a) < 0:
            r.fail(x, f'{k} must be {len(d)} numbers, 0 or more')
        q.values[k] = a
    for k in ('gas_saturation', 'dolomite_share', 'clay_share'):
        if getattr(q, k) > 1:
            r.fail(t.find(k), f'{k} must be from 0 to 1')
    if q.storm_wave_base <= q.fair_weather_wave_base:
        r.fail(v, 'storm_wave_base must be below fair_weather_wave_base')
    if not all(0 < a < 1 for a in q.pore_aspect_ratios):
        r.fail(t.find('pore_aspect_ratios'), 'pore_aspect_ratios must be '
               'between 0 and 1')
    if any(abs(a + b + c - 1) > 1e-6 for a, b, c in q.pore_shares):
        r.fail(v, 'interparticle_share, stiff_share and crack_share must '
               'add up to 1 for every texture')
    if not all(a < 1 for a in q.surface_porosity) or \
            not all(a > 0 for a in q.porosity_decay):
        r.fail(v, 'surface_porosity must be under 1 and porosity_decay '
               'above 0')
    if any(a <= 0 for a in q.calcite[:2] + q.dolomite[:2] + q.clay[:2]) \
            or q.brine[0] <= 0 or q.gas[0] <= 0:
        r.fail(v, 'the moduli of the minerals and fluids must be above 0 '
               '(fluids: no shear)')
    if round(q.sample_interval / q.fine_interval) * q.fine_interval - \
            q.sample_interval > 1e-9 * q.sample_interval or \
            q.fine_interval > q.sample_interval:
        r.fail(v, 'sample_interval must be a whole number of '
               'fine_interval')
    if any(f.textures is None for f in s.factories):
        r.fail(v, '[carbonatePlatform.seismic] needs textures_shallow, '
               'textures_mid and textures_deep for every factory')
