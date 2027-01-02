# SedArch file formats

| File | Use |
|---|---|
| `.toml` | run file (input) and curve files |
| `.grid` | maps (input) and results (output), text |
| `.gridb` | results and maps, binary (32-bit floats) |
| `.pvd`, `.vts`, `.nc` | exported results for ParaView and NetCDF readers (section 6) |
| `.grdecl`, `.zmap`, `.cps`, `.csv`, `.xyz` | exported final layers and horizons for reservoir and mapping programs (section 6) |
| `ensemble.toml`, `.csv` | ensemble file (input; a `.toml` file) and the measures, sensitivity and calibration of an ensemble (output, section 7) |

## 1. Run file (`.toml`)

A run is described in a TOML file. Example (`examples/08_ooid_ramp/run.toml`,
shortened):

```toml
title = "Ooid ramp: carbonate ramp without a rim"
output = "examples/08_ooid_ramp/output/result.gridb"  # .grid (text) or .gridb (binary)

[grid]
cellside = 100  # m

[bathymetry]
file = "examples/08_ooid_ramp/maps/bathymetry.grid"

[sediments]  # ooids, skeletal sand
diameters = [0.35, 0.5]  # mm
base_fractions = [0, 1]

[time]
start = 0
step_duration = 0.1  # ka
step_count = 71  # 7.1 ka in all
sealevel = 0  # m
sealevel_curve = { include = "examples/08_ooid_ramp/curves/sealevel.toml" }

[wave_fronts]
transport = "average"

[[wave]]  # 0.125 m high, 7.23 % of the time
factor = 1
sed_factor = 0.0723
sources = [[90, 0.0625, 3.5]]  # azimuth (deg), amplitude (m), period (s)

# ... one [[wave]] for each of the other five heights

[[growth]]  # ooids
factor = 1  # m/ka, ASSUMED
sed_id = 1
level_curve = { include = "examples/08_ooid_ramp/curves/ooid_level.toml" }

[[growth]]  # skeletal sand
factor = 0.2  # m/ka, ASSUMED
sed_id = 2
level_curve = { include = "examples/08_ooid_ramp/curves/skeletal_level.toml" }
```

### TOML syntax

Comments `#`; strings `"..."` (escapes `\n \t \" \\`) or `'...'`; integers and
decimals (exponent and `_` separators allowed); `true`/`false`; arrays (may span
lines, trailing comma allowed); inline tables `{ k = v, ... }`; tables `[name]`
and arrays of tables `[[name]]`, also with dotted names (`[a.b]`, `[[a.b]]`:
table `b` inside table `a`). Dotted keys, dates, multi-line strings, `inf`
and `nan` are not supported. A key given twice is an error.

### Keys

| Key | Meaning |
|---|---|
| `title` | run title, written to the result |
| `output` | result file, `.grid` (text) or `.gridb` (binary); the folder is created |
| `postprocess` | shell command run after the model (after the export) |
| `export` | a file name or a list: after the run the result is exported to each (`.pvd`, `.vts`, `.nc`, `.grdecl`, `.zmap`, `.cps`, `.csv` or `.xyz`; section 6). Needs `output` |
| `export_every` | with a `.pvd` export, write every n-th time step (default 1; the last step is always written) |
| `continue_from` | an earlier result (`.grid` or `.gridb`): the run continues from its last state (with compaction or lateral motion of faults, its surfaces are first moved by its `HORIZON_SHIFT`, and each layer takes its composition from where it was written, by `HORIZON_DX` and `HORIZON_DY`). `[grid]`, `[bathymetry]` and `[sediments]` are then not allowed, except for the key `mixing_depth` of `[sediments]` |
| `include` | a file name or a list of TOML files merged into this one (keys already present win); also allowed inside a table |
| `initial_tectonics` | map: uplift of the initial state (m); not with `continue_from` |
| `[grid]` `cellside`, `xorigin`, `yorigin`, `rotation` | cell size (m), world position of node (0, 0) (m), rotation (degrees clockwise) |
| `[grid]` `nx`, `ny` | grid size; needed for a `plane` bathymetry, checked against the maps otherwise |
| `[bathymetry]` `file` | a `.grid` map, or a file to import (X Y Z points, `.evg`, IRAP grid; see section 3) |
| `[bathymetry]` `z_factor` | z multiplier for an imported file (−1 for depths positive down) |
| `[bathymetry]` `values` | rows `[[z, z, ...], ...]`, south row first |
| `[bathymetry]` `plane` | `{ z0 = , slope_x = , slope_y = }`: z = z0 + slope_x·x + slope_y·y (slopes in m/m) |
| `[sediments]` `diameters` | grain diameter of each sediment type (mm); at least one per sediment, further values are not used. Required, unless the run continues from an earlier result (`continue_from`): without it the run stops with the file, line and key |
| `[sediments]` `base_fractions` | basement fraction of each type: a number or a `.grid` map each, as many as `diameters`; where they are all 0 the sediments have equal parts. Required, unless the run continues from an earlier result |
| `[sediments]` `mixing_depth` | thickness (m, at least 0.001, default 0.1; both ASSUMED) of the mixing layer at the top of the bed, from which sheet flow, floods and wave drift take their sediment (section 4z3), of the layer that wave currents move sand from (section 4z5b), and of the layer that slope dispersion moves (section 4z4); for the waves of `transport = "average"` it is the depth mixed by burrowing animals (Boudreau 1998: 9.8 ± 4.5 cm; section 4z5) |
| `[sediments]` `roughness` | optional, one value (m, above 0) per sediment: the roughness k_s of the bed where this sediment is the median grain, for the friction of the waves of `transport = "average"` (section 4z5); default 2.5 × the diameter (Soulsby 1997). Reef framework: 0.16 m (measured on a reef flat, Lowe et al. 2005) |
| `[sediments]` `loose_basement`, `rock_wear` | how bare basement is worn (section 4z5). `loose_basement` (default false): waves of `transport = "average"` wear bare rock at most at E = k V² (Zenkovitch 1967, Trenhaile and Layzell 1980), V the largest orbital velocity at the bed (of the wave groups with `sed_factor` above 0), and slope dispersion does not wear it; worn rock becomes sediment with the fractions of the basement. `true`: bare rock is worn as fast as loose grains of its fractions would move (the rule before the wear rate), for waves and slope dispersion. `rock_wear` (m/ka per (m/s)², 0 or more; default 0.0693: 0.06 mm/a at 1 m depth under breaking waves, Vale of Glamorgan, one place, so ASSUMED for any other rock): k; not with `loose_basement = true`. The shoreface waves (`transport = "shoreface"`) and the longshore currents (`[wave_currents]`) keep the loose rule |
| `[sediments]` `mobility_exponent`, `mobility` | how easily slope dispersion moves each size (section 4z4): (1 mm / diameter) to the power `mobility_exponent` (0 to 2, default 0.3, ASSUMED), or `mobility`, one value (0 or more) per sediment, instead. Give one of the two. They act on every process that has no grain-size physics of its own: slope dispersion, sheet flow, stream power, wave currents, wave drift and coastal floods (one law for all, stage 7). Waves go by the settling speed of each size (section 4z5) and rivers by their own transport laws (section 4z6); tides go by the critical velocity of each sediment (`[tide] critical_velocity`). So `mobility` 0 does not keep a size from being moved by waves, `[[channel]]` rivers and turbidity currents, tides, hillslope diffusion or slope failure. Sheet flow and tides settle grains by the law of Ferguson and Church (2004), waves by that of Soulsby (1997). These two and `mixing_depth` are the keys of `[sediments]` allowed with `continue_from` |
| `[time]` `start` | start time (ka, default 0); not with `continue_from` (the run starts at the end of that result) |
| `[time]` `step_duration`, `step_count` | step length (ka, above 0) and number of steps (a whole number, 1 or more). Any other value stops the run with the file, line and key. The time of the end of step n is start + n·step_duration, worked out anew each step in double precision (no sum of steps) |
| `[time]` `substeps` | sub-steps of each step (a whole number, 1 or more; default 1): every process runs once in each sub-step, in the order of the manual, with the sea level the exact mean of the curve over the sub-step; compaction, the layer and its maps come once a step. More sub-steps make the error of the step smaller (`--check-step` measures it), at the cost of time. With one sub-step, tectonics and faults move once a step, after compaction (with `order = "end"`); with more they move in each sub-step, so a difference between one and several also holds this change of order. The step still writes one layer. `[structure] substeps` is the same setting; give one of the two, or both with the same value |
| `[time]` `sealevel`, `sealevel_curve` | initial sea level (m) and sea level through time (time ka, level m). The initial sea level is the one recorded in the starting layer (with `continue_from`: the last layer of that result, written again); without it, the curve at the start. A process uses in each (sub-)step the mean of the curve over it, from the area under its straight pieces (a peak inside a step counts); the layer records the level at the end of the step. With `sealevel` and no curve, the sea stays at `sealevel` |
| `[testing]` `no_balance` | for timing only (`true`/`false`, default `false`): the balance passes after each process are left out, so eqs. 1 and 6 are not checked (validation/loop_benchmarks.py, test 16). The results are the same; the run is not checked |
| `[structure]` `order`, `substeps` | when tectonics and faults move the surface in a step, one table: `order = "end"` (default) after the other processes, `"start"` before them, so that sediment answers the new relief in the same step; `substeps` (default 1) splits each step into that many equal parts, each with its own move and transport (for fast faults); it is the same setting as `[time] substeps`, and two different values are an error. The step still writes one layer. Results depend on these as on `step_duration`; the total tectonic motion does not |
| `[structure]` `fold_layers`, `fold_depth_step`, `stack_thrusts` | with faults (section 4): `fold_layers = true` moves each buried layer by the fault displacement at its own depth (fault profiles that change with depth; levels `fold_depth_step` m apart, default 100); `stack_thrusts = true` (needs `lateral` thrusts) carries thrust sheets over their footwall and sums the sediment they bury in `FAULT_BURIED` |
| `[thrust_sequence]` `faults`, `rule`, `slip`, `critical_taper` | one fault of a list slips at a time (section 4): `faults` fault numbers (1, 2, ... in file order, at least 2), `rule` `"slip"` (each in turn until it has slipped `slip` m: one value or one per fault) or `"taper"` (critical-taper wedge, `critical_taper` in degrees) |
| `[[dispersion]]` `diffusivity`, `mobility`, `level_curve`, `time_curve`, `map`, `wave_base`, `wave_erosion_rate`, `shoreface_length`, `factor` | `diffusivity` (m²/ka, required; 0 or more) of a size with mobility 1, which is 1 mm sand unless mobilities are given, and its multipliers (0 or more) by elevation above sea level, time and position (section 4z4). `mobility`: one value per sediment for this group, instead of those of `[sediments]`; 0: the group does not move that size. `factor` is the old key: `diffusivity` = 10000 × `factor`; a group has one of the two. `wave_base` (m below sea level; default 0, none) adds a wave base, applied after the diffusion of each step: <br>• sea floor shallower than the base is eroded down to it, by at most `wave_erosion_rate` (m/ka; default 0, no cap) × the step; <br>• nothing is laid above the base; the load goes down the steepest path over the sea floor and is laid where there is room below the base (or in the first hollow), never on land. <br>The base is reached `shoreface_length` (m, default 0: at the shoreline) from the shoreline, with depth growing as distance^(2/3). The largest values of all groups are used. Case: `case_studies/gulf_of_lions_500ka` |
| `[[growth]]` `factor`, `sed_id`, `level_curve`, `surface_light`, `saturating_light`, `light_extinction`, `time_curve`, `energy_curve`, `bed_speed_curve`, `bed_speed_slope`, `clarity_curve`, `map`, `factory`, `mud_mixing`, `clarity_distance` | in-situ growth rate (m/ka) of sediment `sed_id` and its multipliers (multiplied together): `level_curve` vs elevation relative to sea level (m), or instead the light law of Bosscher and Schlager (1992), G = `factor` tanh((I0/Ik) e^(−k w)) at water depth w, from `surface_light` I0 and `saturating_light` Ik (µE/m²/s, both or neither, only their ratio counts) and `light_extinction` k (1/m), all above 0 and not with `level_curve`; `energy_curve` vs wave energy, `bed_speed_curve` vs the largest speed of the waves at the bed (m/s; needs `[[wave]]`), not applied where the bed is steeper than `bed_speed_slope` (degrees, above 0 and below 90; not given: applied everywhere; section 4m), `clarity_curve` vs turbidity: the rate (m/ka) at which sediment that is not grown builds up under water in the step, spread over the length L = √(D h / w_s) in each wet cell (h water depth, w_s the settling speed of the finest sediment, Soulsby 1997; D = `mud_mixing`, m²/s, default 0.3, ASSUMED), or over `clarity_distance` (m) when given (0: not spread); `mud_mixing` and `clarity_distance` are one value for the run: groups that give one must give the same value, and the two are not given together (written as `TURBIDITY_MAP`; 0 is clear water); `factory` (`"tropical"`, `"cool_water"` or `"mud_mound"`) a carbonate factory preset that gives `level_curve` (tropical: the light law) and `clarity_curve` where they are not given (section 4m). A group without `level_curve`, light keys, factory or rules grows at its rate at any height (a supply). The light law and the factories give no growth above sea level; a `level_curve` is used as given (a value above 0 above sea level lets the group build up there). Growth is solved exactly over the step (section 4m). A `factor`, `map` or curve value below 0 is an error |
| `[[fuzzy_set]]` `name`, `variable`, `points` | a fuzzy set (Nordlund 1999): `variable` one of `water_depth` (m below sea level), `wave_energy` (as `WAVE_ERG_MAP`: W/m, or W/m² with `transport = "shoreface"`; needs `[[wave]]`), `clastic_rate` (m/ka, as `TURBIDITY_MAP`), `slope` (degrees) or `growth` (m/ka); `points` rows [value, membership 0-1], values increasing, linear in between and flat beyond. A `growth` set needs a membership above 0 |
| `[[fuzzy_rule]]` `growth`, `when`, `then` | a fuzzy rule for `[[growth]]` group `growth` (1, 2, ... in file order; default 1): `when` a list of set names (prefix `"not "` for the complement), combined by the minimum; `then` a `growth` set, cut at the truth of the rule. The sets of all rules of a group are combined by the maximum and the rate (m/ka) is their centroid; it replaces the group's curves (a group with rules may not have `level_curve`, `energy_curve`, `bed_speed_curve`, `clarity_curve` or `factory`), still times `factor` and `map`, under water only. Example 91 |
| `[[channel]]` `factor`, `sources`, `time_curve`, `flood_share`, `mud_with_sand`, `avulsion_depths`, `mouth_bar_widths`, `bank_migration`, `old_bank_speed`, `mud_bank_speed`, `mud_plugs`, `bank_height`, `full_width`, `avulsion_above_plain`, `belt_to_depth`, `flood_mud_length`, `flood_mud_far_share`, `event_period`, `event_duration`, `drag`, `spreading_angle`, `source_width`, `source_thickness`, `mud_critical_stress`, `mud_erosion_rate`, `fresh_mud_stress`, `fresh_mud_rate` | rivers, lakes and deltas from point sources (one row per source; section 4z6); with `event_period` and `event_duration` turbidity currents (section 4z7) |
| `[[wave]]` `factor`, `sed_factor`, `sources`, `time_curve` | waves and the sediment they move (section 4z5). `sources` rows: azimuth the waves come from (degrees), amplitude (m), period (s); 2 × amplitude is the (significant) wave height in deep water. `factor` (0 or more): multiplies the height; with `[wave_fronts]` `transport = "shoreface"` it is the share of the time these waves act (0 to 1). `sed_factor` (0 or more; default 1 with `transport = "average"`, 0 with `"shoreface"`): multiplies the sediment moved by this group; 0: none (such a group also wears no bare rock); 1 with `"average"`: the published rates. `time_curve` (by time, ka): multiplies the wave height |
| `[wave_currents]` `transport_coefficient`, `drag`, `mixing`, `breaker_index`, `bed_smoothing`, `west_inflow`, `east_inflow`, `south_inflow`, `north_inflow`, `<edge>_inflow_curve` | the longshore current and sand drift of waves that break at an angle, one table; needs `[[wave]]`; all keys optional (section 4z5b). `transport_coefficient` (0 or more, default 0.39): k of the drift formula, significant breaking height; `drag` (> 0, default 0.01): bottom friction coefficient of the current; `mixing` (above 0 and below 0.4, default 0.2, ASSUMED): lateral mixing across the surf zone; `breaker_index` (> 0, default 0.78): breaking height over depth; `bed_smoothing` (m, 0 or more, default 200, ASSUMED): length over which the bed is smoothed for the direction of its contours and its slope; `<edge>_inflow`: the sand that comes in over an open edge, `"none"` (default), a supply in m³/s of each sediment, or `"continues"`. The keys `factor`, `sed_factor` and `max_depth` of earlier versions are refused |
| `[wave_fronts]` `transport`, `neighbours`, `roughness`, `friction`, `breaking`, `breaker_index`, `transport_efficiency`, `max_change`, `onshore_efficiency`, `west_edge`, `east_edge`, `south_edge`, `north_edge` | the rule for the waves, one table; needs `[[wave]]` (section 4z5). `transport`: `"average"` (default) or `"shoreface"`. All other keys are settings of `"shoreface"` and an error without it. `neighbours`: 0 (default) arrival times by fast marching, or 4, 8 or 16 for shortest paths. `roughness` (m; default −1: 2.5 × the mean grain diameter of the sediments, classes above 1 m left out) gives the friction factor of Swart (1974), 0: no friction; `friction` (> 0) a fixed friction factor instead. `breaking`: `"irregular"` (default; Battjes and Janssen 1978), `"limit"` (sharp limit of Miche 1944, H ≤ 0.142 L tanh(kd)) or a number from 0 to 0.142, as in older files: the sharp limit with that constant, 0: no breaking. `breaker_index` (> 0): fixed γ of irregular waves instead of eq. 5a; not with the sharp limit. `transport_efficiency` (0 to 1, default 0.01): ε of eq. 9. `max_change` (m, > 0, default 1): the waves are computed again when the bed has changed by this much. `onshore_efficiency` (default 0, off): the fraction of the dissipated power that drives onshore drift of the classes the waves lift (threshold of Soulsby and Whitehouse 1997), in place of the onshore part of eq. 8; no published value, a sensitivity setting. `west_edge` … `north_edge`: `"open"` (default), `"offshore"`, `"pinned"`, `"ghost"` or `"closed"`, how the sediment moved by waves crosses that edge of the grid (section 4z5, Grid edges). Example 90 |
| `[[sheet_flow]]` `factor`, `map`, `time_curve`, `sed_factor`, `plume_length`, `manning` | unconfined flow from sources over the land: `map` (required) gives the sources, `factor` the water (m³/s) per unit of the map; the water runs downhill, split among the lower neighbours by slope, and carries `sed_factor` × discharge × slope × time (m³ per m³/s, unit slope and ka) of sediment, eroding below and depositing (coarsest first) above that; at the sea coarse grains fill the water next to the entry up to sea level and fine ones spread as a plume, `plume_length` (m, default 2000) being the decay length of the finest sediment (others settle faster). Fines too fill the water only up to sea level: what would stand above it goes to the nearest cells with room (within 30 cells), and what finds none leaves the model and is logged (stream power and inland floods the same). The flow takes rock of any `erodibility` of a bedrock unit. `manning` (s m^(-1/3), above 0 and below 1, default 0.03, ASSUMED; one value for all groups): roughness of the ground, for the depth of the flow in `SFLOW_DEPTH_MAP` only; it moves no sediment |
| `[compaction]` `porosity`, `decay_length` | mechanical compaction by burial, one table, one value per sediment each: porosity at the surface (0 to below 1) and the depth (m) at which it falls to 1/e of that (φ = φ0·e^(−z/c)); a layer takes the thickness-weighted mean of its sediments. A layer keeps its solid and thins as it goes deeper, after the other processes of the step; it does not swell when erosion unloads it. Typical values for deep burial: sand 0.49 and 3700 m, shale 0.63 and 1960 m, chalk 0.70 and 1400 m; young muds near the surface are looser and compact faster (example 25: 0.75 and 300 m). Without `[compaction]` nothing compacts, and the processes that need a porosity take 0.4 for every sediment: a value for sand (ASSUMED for mud, which is far looser when it settles; the volume of a deposit of mud is then too small) |
| `[backstrip]` `grain_density`, `mantle_density`, `water_density` | backstripping after the last step, one table (section 4k; needs `[compaction]`): `grain_density` (kg/m3, one value or one per sediment, default 2650), `mantle_density` (default 3300), `water_density` (default 1030) |
| `[synthetic]` `matrix_velocity`, `grain_density`, `porosity`, `decay_length`, `fluid_velocity`, `fluid_density`, `basement_velocity`, `basement_density`, `replacement_velocity`, `datum`, `frequency`, `sample_interval`, `length`, `well_step` | synthetic seismic and wells after the last step, one table (section 4n): `matrix_velocity` (m/s, one value or one per sediment; required), `grain_density` (kg/m3, default 2650), `porosity` and `decay_length` (per sediment; default those of `[compaction]`, required without it; no `decay_length`: constant porosity), `fluid_velocity` 1500 m/s and `fluid_density` 1030 kg/m3 (pore water and sea), `basement_velocity` 4500 m/s and `basement_density` 2600 kg/m3, `replacement_velocity` 2000 m/s (above sea level), `datum` (elevation of time zero, m; default the highest of the final surface and sea level), `frequency` (Ricker peak, Hz, default 30), `sample_interval` (ms, default 2, at most 65), `length` (ms; 0, the default: to the deepest basement plus the wavelet), `well_step` (m, default 0.5) |
| `[[seismic]]` `file`, `x`, `y`, `every` | a synthetic seismic line or volume, one table each (needs `[synthetic]`): `file` (`.sgy` or `.segy`, in the folder of the result; required), `x`, `y` (m from the grid origin: a number for the nearest node line, `[min, max]`; absent: the whole grid), `every` (every n-th node, default 1) |
| `[[well]]` `name`, `x`, `y`, `file` | a synthetic well log at the node nearest to `x`, `y` (m from the grid origin; required), one table each (needs `[synthetic]`): `name` (required), `file` (`.las`, in the folder of the result; default `<name>.las`) |
| `[provenance]` `basement`, `channel`, `growth`, `pelagic`, `bedrock_unit`, `edge_inflow` | provenance tracking, one table (section 4o): the names of the sources (letters, digits and `_`, at most 24; the same name in two places is one source). `basement` (default `"basement"`) the basement, the initial deposits and what is eroded from them; `channel` one name, or one per channel source (all `[[channel]]` groups, in file order; default `channel1`, `channel2`, ...); `growth` one name, or one per `[[growth]]` group (default `"growth"`); `pelagic` (default `"pelagic"`) the pelagic and hemipelagic rain; `bedrock_unit` one name, or one per `[[bedrock_unit]]` (default the `basement` name; a unit with its own name needs its own `fractions`); `edge_inflow` (default `"edge_inflow"`) the supply over the edges of `[wave_currents]`. Not with `continue_from` |
| `[[facies]]` `name`, `water_depth`, `sediments`, `fraction`, `thickness`, `net` | facies classification, one table per class, in order (section 4p): `name` (required; no spaces, commas or slashes), `water_depth` `[min, max]` (m below sea level at the end of the step; negative above it), `sediments` and `fraction` `[min, max]` (part of the deposit made of those grain classes, 1 = SED1, ...; given together), `thickness` `[min, max]` (m, the deposit of the step), `environments` (names of `ENV_CLASS` classes, needs `[paleoEnvironment.classes]`, section 4z), `net = true` (a net, reservoir facies; default false). A rule not given always holds; the first class whose rules hold is taken |
| `[[tectonics]]` `factor`, `map`, `time_curve` | vertical uplift / subsidence: `factor` (m/ka) × `map` × `time_curve`; over a step the exact integral of the time curve (taken linear between its points) is used, so the uplift does not depend on the step length |
| `[[fault]]` | a kinematic fault (section 4) |
| `[flexure]` `elastic_thickness`, `mantle_density`, `sediment_density`, `water_density`, `tectonic_density`, `youngs_modulus`, `poisson_ratio`, `plate_age`, `isotherm`, `mantle_temperature`, `thermal_diffusivity`, `west_edge`, `east_edge`, `south_edge`, `north_edge`, `plate_spacing`, `update_interval` | flexural isostasy, one table (section 4b); `elastic_thickness` Te (m, a number or a map) or `plate_age` (Ma at the start, a number or a map) is required, not both; Te 0 is local (Airy) isostasy. Defaults: 3300, 2300 and 1030 kg/m³, 0 (structural uplift is no load), 7·10¹⁰ Pa, 0.25; `isotherm` 450 and `mantle_temperature` 1300 (°C above the surface), `thermal_diffusivity` 10⁻⁶ m²/s; edges `"open"` (default), `"broken"` or `"fixed"`; `plate_spacing` (m, 0: automatic); `update_interval` (ka, 0: every step) |
| `[[horizontal_motion]]` `start`, `end`, `east`, `north` | horizontal motion of the ground, one table per time window (section 4b2): `start`, `end` (ka, required), `east`, `north` (m moved over the window; a number or a map; one or both required) |
| `[stream_power]` `erodibility`, `m`, `n`, `runoff`, `transport`, `sediment_erodibility`, `plume_length`, `rain_gradient`, `wind_azimuth`, `windward_factor` | stream-power erosion of the land, one table (section 4c); `erodibility` (above 0) is required. Defaults: m 0.5, n 1, runoff 0.5 m/a, transport 10⁶, sediment_erodibility 1, plume_length 2000 m; orographic rain off (0) |
| `[landformDynamics]` and its tables `.rivers`, `.offshore`, `.creep`, `[[landformDynamics.rain_period]]`, `.orographic` | river erosion and deposition, offshore spreading with hyperpycnal flows and soil creep (linear or non-linear) on one drainage network (section 4u); not with `[stream_power]` or `[hillslope]`; with `[slope_failure]` |
| `[paleoEnvironment]` `combine`, `lime_mud_sediment`; `[[paleoEnvironment.producer]]`, `[[paleoEnvironment.interaction]]` | producer communities: interacting populations that grow from the environment of each node and lay down their own sediment and lime mud (section 4w) |
| `[carbonatePlatform]` `insolation`, `insolation_curve`, `cellular_every`, `random_seed`, `survive`, `colonise`, `edges`, `on_exposure`, `exposure_at`, `neighbour_depth_limit`, `production_curve`, `occupancy`, `colonise_by`, `covered_nodes`, `settling_half_life`, `breakdown_rate`, `reworked_above_sea`, `transport_solver`, `transport_substeps`, `loose_in_depth`, `supply_mixing`, `supply_yield`, `open_sea_depth`, `soil_sediment`, `soil_rate`, `soil_depth`, `statistics`, `statistics_node`, `statistics_threshold`, `statistics_shuffles`, `tidal_range`, `shallowest_production`, `onshore_transport`, `onshore_direction`, `wave_length`, `refraction_sensitivity`, `deposit_depth`, `flow_stress`, `flow_stress_depth`, `downslope_transport`, `downslope_keep`, `downslope_stop`, `cross_platform_transport`, `current_azimuth`, `current_azimuth_spread`, `current_depth_limit`, `suspension_grain_size`, `entrain_min_thickness`, `suspension_settle`, `flow_stop_thickness`, `gravity_concentration`, `gravity_concentration_limit`, `gravity_stop_speed`, `gravity_dispersion`, `gravity_deposit_share`, `gravity_deposit_growth`, `gravity_flow_thickness`, `gravity_deposit_porosity`, `platform_trajectory`, `platform_top_rate`; `[[carbonatePlatform.factory]]`; `[carbonatePlatform.seismic]` | light-driven carbonate factories, the occupancy automaton that decides where each grows, the active layer, the onshore, downslope or cross-platform transport that moves the carbonate, the facies statistics of the deposition and the seismic of one section (section 4z2) |
| `[paleoEnvironment.water]`, `[[paleoEnvironment.inflow]]`, `[paleoEnvironment.suspension]`, `.light`, `.temperature`, `.salinity`, `.nutrients` | environment fields: steady flow from rivers to the open sea, suspended load that disperses and settles, light, temperature, salinity and nutrients, read by the producers (section 4x) |
| `[[paleoEnvironment.wind]]`, `[paleoEnvironment.aeolian]` | wind-blown sediment: saltating sand moved downwind by its saturated flux, deflation and lags, sand laid in water, dust settling downwind as loess; optional slab dunes and fetch-limited beach supply (section 4y) |
| `[paleoEnvironment.classes]` | the depositional environment of every node in every step (`ENV_CLASS`: alluvial, aeolian dune, sand sheet, loess, lake, lagoon, shoreface, reef, inner, mid and outer ramp, slope, basin), kept with the layers for `[[facies]]` and the wells (section 4z) |
| `[highEnergyEvents]` and `[[highEnergyEvents.flood]]` | tsunami and storm-surge sand sheets laid from the shoreface over the land, and inland extreme or outburst floods (section 4v) |
| `[[bedrock_unit]]` `base`, `erodibility`, `fractions` | a unit of the rock under the deposits, one table per unit (section 4l): `base` (m, a number or a map; required) its base in the frame of the rock, `erodibility` (0 or more; required) the factor on the `[stream_power]` or `[landformDynamics.rivers]` erodibility where it crops out, `fractions` (one per sediment, default the `[sediments]` `base_fractions`) what it sheds when eroded |
| `[hillslope]` `diffusivity`, `critical_slope` | hillslope diffusion of the land, one table (section 4d): `diffusivity` (m²/ka, required), `critical_slope` (m/m; 0 or absent: linear) |
| `[slope_failure]` `critical_angle`, `runout_angle`, `fine_diameter`, `turbidite_angle`, `bedrock`, `submarine_only`, `failure_depth` | slope failure, one table (section 4e): `critical_angle` (degrees, one per sediment, required), `runout_angle` (degrees, default 2), `fine_diameter` (mm; finer grains run on as turbidity currents; 0, the default: none), `turbidite_angle` (degrees, default 0.5), `bedrock` (the basement may fail too; default false), `submarine_only` (default false), `failure_depth` (m of the column whose composition sets the critical angle; 0, the default: the top layer) |
| `[tide]` `range`, `factor`, `critical_velocity`, `period`, `open_depth`, `excursion`, `time_curve` | tides, one table (section 4g): `range` (tidal range, m; required, 0: off), `factor` (erosion rate scale, m/ka, required), `critical_velocity` (m/s, one per sediment, required), `period` (h, default 12.42), `open_depth` (the sea starts at the grid edges deeper than this below the mean sea level, m, default 10, ASSUMED: set it for a shallow bay, section 4g), `excursion` (longest tidal excursion, m; default 0: that of the current, without a limit), `time_curve` (factor of the range vs time) |
| `[pelagic]` `rate`, `composition`, `hemipelagic`, `hemipelagic_composition`, `shore_length`, `min_depth`, `full_depth`, `carbonate`, `lysocline`, `ccd`, `time_curve` | pelagic and hemipelagic rain, one table (section 4h): `rate` (pelagic rain, m/ka) and/or `hemipelagic` (rain at the shore, m/ka), one of them required; `composition` (parts of each sediment in the pelagic rain, required), `hemipelagic_composition` (default: `composition`), `shore_length` (m, default 20000), `min_depth` (m, default 0), `full_depth` (m, default 100), `carbonate` (sediments that dissolve, 1 = SED1), `lysocline` (m; 0, the default: `ccd`), `ccd` (m; 0, the default: no dissolution), `time_curve` (factor of the rates vs time) |
| `[organic]` `productivity`, `productivity_map`, `burial_max`, `burial_rate`, `anoxic_efficiency`, `anoxic_rate`, `hardground_rate`, `omz_top`, `omz_bottom`, `stagnant_depth`, `dry_density`, `time_curve` | organic matter (TOC), one table (section 4i): `productivity` (primary production, gC/m2/a, required), `productivity_map` (factor of it, a map: `map("file.grid", "NAME")`), `burial_max` (oxic burial at fast deposition, default 0.6), `burial_rate` (cm/ka of half `burial_max`, default 30), `anoxic_efficiency` (burial without oxygen, default 0.3), `anoxic_rate` (cm/ka of half of it, above 0, default 1, ASSUMED), `hardground_rate` (cm/ka below which nothing is kept, 0 or more, default 0.2, ASSUMED), `omz_top`, `omz_bottom` (oxygen-minimum zone, m of water; 0, the default: none), `stagnant_depth` (m of water below the sill that hold no oxygen; 0, the default: no stagnation), `dry_density` (kg/m3, default 1600), `time_curve` (factor of the productivity vs time) |
| `[salt]` `thickness`, `roof`, `viscosity`, `load_spread`, `salt_density`, `overburden_density`, `water_density` | salt flow, one table (section 4j): `thickness` (salt thickness, m, a number or a map; required), `roof` (overburden on the salt at the start, m, a number or a map; default 0), `viscosity` (Pa s, default 1e19), `load_spread` (m over which the overburden smooths the head, default 500), `salt_density` (kg/m3, default 2200), `overburden_density` (default 2300), `water_density` (default 1030) |
| `[karst]` `rate`, `soluble`, `cover`, `time_curve` | subaerial exposure and karst, one table (section 4f): `rate` (m of soluble sediment dissolved per ka above the sea, required), `soluble` (the sediments that dissolve, 1 = SED1, required), `cover` (m of insoluble sediment that seals the surface, default 1), `time_curve` (factor of the rate vs time, for the climate) |
| `[cementation]` `from`, `to`, `marine_rate`, `marine_depth`, `marine_max_depth`, `meteoric_rate`, `meteoric_depth`, `time_curve` | early cementation, one table (section 4m): `from` (sediments cemented, 1 = SED1) and `to` (the cemented sediment of each, required), `marine_rate` and `meteoric_rate` (part of the grains cemented per ka, 1/ka; one of them required), `marine_depth` (m below the sea floor, default 1), `marine_max_depth` (m of water at most, default 30), `meteoric_depth` (m below the surface, default 10), `time_curve` (factor of both rates vs time) |
| `[checkpoint]` `every`, `times`, `keep` | checkpoints for a restart, one table (section 4q): `every` (a whole number of steps, 1 or more: after steps n, 2n, ...) and/or `times` (ka: after the step that ends within half a step of each); `keep` `"last"` (default: a new checkpoint removes the one this run wrote before) or `"all"`. One of `every`, `times` is required |
| `[stability]` `diffusion_number`, `cap_factor`, `on_limit` | increments of the explicit schemes, one table (section 4r): `diffusion_number` (largest diffusion number, above 0: of a sub-step of slope dispersion, default 1, and, if at most 0.25, of an increment of hillslope diffusion, which otherwise uses its own count), `cap_factor` (factor on every cap of increments and passes, 1 to 1000, default 1), `on_limit` `"warn"` (default) or `"stop"` (stop the run when a cap cut a call short) |
| `[budget]` `file` | grain-class budget, one table (section 4s): `file` (required) the CSV written in every step, one row per process, of the change of each grain class above the basement; the log ends with the totals |
| `[sequence]` | shoreline trajectory and systems tracts (section 4t): `file` (optional) a CSV written in every step; `still_move` (m, default half a cell side) a shoreline move below which the shoreline counts as still; `sections` ([x0, y0, x1, y1] rows, m), `points` ([x, y] rows, m), `shelf_break_angle` (degrees, default 0.025), `smoothing` (cells, default 1), `section_file`, `point_file`, `wheeler_file`: dip sections and points measured every step (shoreline and shelf-edge trajectories, dA and dS, stacking, Wheeler data); maps `ACCOMMODATION`, `A_TO_S` and `SYSTEMS_TRACT` in every step and a table at the end of the log |
| `[maps]` `erosion` | `erosion = true` writes `EROSION` and `EXHUMATION` with every step (section 5) |
| `[thermal]` `beta`, `rift_end`, `time_constant`, `e0` | thermal subsidence after rifting, one table (section 4b): `beta` (required) a map of the stretching factor (1 or more), `rift_end` (required) the time stretching ended (ka; before or during the run), `time_constant` (ka, default 62800), `e0` (m; default 3200, or 3200·(ρm − ρw)/ρm with `[flexure]`) |

- **Process groups.** Each `[[name]]` table is one group (one channel group,
  one fault, ...); `factor` is required in each. A single group may be written
  `[name]`. A group with factor 0 is off.
- **Curves and tables** (`*_curve`, `sources`, `trace`): rows
  `[[a, b], [c, d], ...]`, or `{ include = "file.toml" }`, a TOML file holding
  one array key (`examples/*/curves/*.toml` use `curve = [...]`). Curves are
  interpolated linearly and hold their first or last value outside their range.
- **Maps** (`map`, `base`, `base_fractions` entries, ...): a `.grid` file,
  `{ values = [[...], ...] }`, or points in world coordinates (an
  interpreted horizon: X Y Z, CSV or IRAP, resampled on the grid; section
  3): `"top_reservoir.xyz"` or `{ file = "top.xyz", z_factor = -1 }` for
  depths positive down. All maps must have the size of the bathymetry.
- **Paths** are relative to the current folder (the run folder), or to the run
  file's folder when the environment variable `SEDARCH_RUN_RELATIVE` is set.
- **Checks.** The run stops with `file:line` and a message on an unknown key,
  a wrong type or value name, a missing `factor`, several bathymetry sources,
  maps of the wrong size, or `.grid` header values that disagree with `[grid]`.

## 2. Maps (`.grid`)

One map per file: an optional header, then `NAME =` and NY rows of NX values,
south row first, values west to east. `!` starts a comment.

```
NX = 35
NY = 35
CELLSIDE = 100          ! optional header: NX, NY, CELLSIDE,
XORIGIN = 0             !   XORIGIN, YORIGIN, ROTATION
BATHYMETRY =
 -40.71 -40.81 ...      ! row iy = 0 (south), 35 values
 -40.30 -40.32 ...
 ...
```

- `NX`/`NY` must match the data.
- Numbers are separated by spaces, tabs or commas (`1 2 3`, `1, 2, 3` or
  `1,2,3`). Decimals are written with a point. A row with commas inside the
  numbers and spaces between them (`1,5 2,5`) is refused, and so are an empty
  value (`1,2,`) and a number too large for a 32-bit float.
- A last line without a line end gives a warning: the file may be cut off.
- For the bathymetry map, a header value that `[grid]` does not give is taken
  from the header; a value `[grid]` does give must be equal. Other maps must
  agree with the grid.
- The name (`BATHYMETRY`, `TECTONICS`, ...) is informative: the TOML key says
  what the map is.
- A map may also be a `.gridb` file holding one grid.
- Groups of a process (`[[dispersion]]`, `[[growth]]`, `[[tectonics]]`)
  that have no `map` are uniform (factor 1) where other groups of the
  same process have one.

The grid has nx (west–east) × ny (south–north) nodes; node (ix, iy) is at
x = ix·cellside, y = iy·cellside in model coordinates.

## 3. Surfaces

**Names.** The first surface of a result is `BATHYMETRY`; the surface at the
end of each step is `SURFACE_<time>`, time in ka:

| Time (ka) | Name |
|---|---|
| −45955 | `SURFACE_N45955` |
| 0 | `SURFACE_0` |
| +100 | `SURFACE_P100` |
| +12.5 | `SURFACE_P12p5` (`p` = decimal point) |

**Forecasting.** Time runs forward: a run from `start` ends at
`start + step_count·step_duration`, and future (positive) times are allowed.
Time curves are not extrapolated, so a forecast needs curve points for the
future.

**Import.** Instead of a `.grid` map, `[bathymetry] file` can name a file in
world (e.g. UTM) coordinates:

- an IRAP classic ASCII grid (first number `-996`): the defined nodes (null
  9999900), with the IRAP rotation applied;
- otherwise X Y Z text (also EarthVision `.evg`): the first three numbers of
  each line, separated by blanks, tabs, commas or semicolons; lines starting
  with `#` or `!` and header lines are skipped; |z| ≥ 9999900 is null.

The name of a SedArch map must end in `.grid` (or `.gridb`). Under any other
name it is refused, because its rows would be read as points.

Node (ix, iy) is at x = XORIGIN + (ix·cos r + iy·sin r)·CELLSIDE,
y = YORIGIN + (−ix·sin r + iy·cos r)·CELLSIDE, r = rotation clockwise. Without
`xorigin`/`yorigin` the origin is the lowest grid corner of the data; without
`nx`/`ny` the grid covers the data. The points are resampled by linear
interpolation in their Delaunay triangulation (exact integer geometry, so the
result is the same on every platform). Nodes outside the data take the value
of the nearest point; the log gives their count.

**Horizons and fault traces from an interpretation.** Any map of the run
file (a `[[bedrock_unit]] base`, a `[[tectonics]] map`, `initial_tectonics`,
...) can be such a points file too:

```toml
[[bedrock_unit]]
base = { file = "interpretation/cover_base_depth.xyz", z_factor = -1 }
```

and a fault trace (section 4) can be a line of an interpretation export:

```toml
[[fault]]
trace = { file = "interpretation/faults.csv", name = "F1" }
```

The lines are read from

- a CSV or text file with a header naming the columns: `x` (or `easting`,
  `east`, `x_utm`), `y` (or `northing`, `north`, `y_utm`) and the line
  (`name`, `fault`, `fault_name`, `id`, `line`, `polyline`, `segment`,
  `stick`); the rows of one line follow each other (e.g. a Petrel export
  `Fault,X,Y,Z`);
- otherwise X Y [Z] rows, the lines separated by a blank line, a line
  starting with `>` (GMT; the text after it names the line) or a row
  `999 999` (Petrel and IRAP lines).

`name` is the line's name, or its number from 1 (unnamed lines are named
by their number); it may be left out when the file holds one line. Z is
not used: the trace is where the fault meets the surface. The points are
turned into model coordinates with the grid's origin, rotation and cell
side; the log lists every map and trace imported. The grid must be placed
when they are read: with `[bathymetry]` imported from points as well,
give `xorigin`, `yorigin`, `nx` and `ny` in `[grid]` (a `.grid`
bathymetry gives the size, `[grid]` the origin and rotation). Example:
`59_imported_fault_interpretation`.

## 4. Faults

Each `[[fault]]` table is one fault. Its vertical displacement is added to the
tectonic uplift every step, so faults combine with `[[tectonics]]` groups.

| Key | Meaning | Default |
|---|---|---|
| `factor` | slip rate on the fault plane (m/ka); 0 switches the fault off | required |
| `trace` | surface trace, rows `[x, y]` in m (model coordinates), at least 2 points, or a line of an interpretation file in world coordinates, `{ file = "faults.csv", name = "F1" }` (section 3) | required |
| `type` | `"normal"`, `"reverse"`, `"dextral"`, `"sinistral"`, `"rake"` | normal |
| `rake` | degrees, for type `"rake"`: −90 normal, +90 reverse, 180 dextral, 0 sinistral | 0 |
| `dip` | degrees, 0 < dip < 90 | 60 normal, 45 reverse, 70 strike-slip |
| `hw_side` | 1: hanging wall right of the trace direction (first → last point), −1: left | 1 |
| `strike` | reference strike azimuth (degrees from north) for the slip direction | first → last trace point |
| `hw_decay` | e-folding distance of the hanging-wall motion (m) | 4000 |
| `fw_decay` | e-folding distance of the footwall motion (m) | `hw_decay`/2 (strike-slip: `hw_decay`) |
| `fw_ratio` | footwall / hanging-wall motion (dip-slip part); negative = no footwall motion | 0.25 |
| `taper` | along-strike taper: `"elliptical"`, `"bell"`, `"none"` | elliptical |
| `time_curve` | slip-rate multiplier through time | 1 |
| `link_to` | number of another fault (1, 2, ... in file order) this one hard-links to | none |
| `link_threshold` | accumulated slip (m) of this fault at which it links | 0 |
| `lateral` | `true`: the sediment columns also move horizontally with the fault blocks | false |
| `lateral_decay` | e-folding distance (m) of the lateral motion away from the trace; 0: rigid blocks | 0 |
| `profile` | cross-fault profile: `"decay"`, `"inclined_shear"`, `"trishear"`, `"elastic"`, `"fault_bend"`, `"detachment_fold"` | decay |
| `detachment_depth` | inclined shear: depth (m) of the detachment the listric fault flattens into; fault bend: depth of the lower flat; detachment fold: depth of the detachment | 6000 |
| `flat_depth` | fault bend: depth (m) of the upper flat the ramp climbs onto; 0: the ramp reaches the surface | 0 |
| `fold_width` | detachment fold: half-width (m) of the fold | 2 × `detachment_depth` |
| `shear_angle` | inclined shear: angle of the antithetic shear from horizontal (degrees, up to 90 = vertical) | 60 |
| `tip_depth` | trishear, elastic: depth (m) of the upper tip; 0: the fault reaches the surface | 0 |
| `trishear_angle` | trishear: apex angle of the shear zone in front of the tip (degrees) | 60 |
| `propagation` | trishear, elastic: tip propagation / slip (P/S); the tip rises as the fault slips | 0 |
| `bottom_depth` | elastic: depth (m) of the lower edge of the fault | 10000 |

- The rake gives the horizontal motion of the hanging wall relative to the
  reference strike. On each trace segment the part of it normal to the segment
  gives the vertical motion: throw = opening·tan(dip), shared between hanging
  wall 1/(1+r) and footwall r/(1+r), r = `fw_ratio`. Strike-slip gives
  subsidence at releasing bends (pull-apart) and uplift at restraining bends:
  opening·tan(dip)/2 on each side, the drop of a keystone between two facing
  faults of that dip. This rule and its decay with distance are geometry, not
  a published law: natural strike-slip faults are often nearly upright, so
  `dip`, `hw_decay` and `fw_decay` shape the trough and its volume here and
  are no measured values. `profile = "elastic"` (Okada 1985) is the published
  choice.
- Each node moves with the piece of the trace nearest to it, so the motion
  does not depend on the number of points the trace is drawn with, nor on how
  far its strands run past the grid (with `taper = "none"`). Where the nearest
  point is a bend, the opening is taken along the line from the bend to the
  node, as on an arc of no radius. On the inner side of a sharp bend the
  motion jumps where the two pieces are equally near; draw the bend as an arc
  for a smooth change. The motion decays as exp(−distance/decay) away from
  the trace and tapers to zero at the tips.
- Overlapping faults add up, so two en-echelon faults make a relay ramp
  between them by themselves (soft linkage).
- Hard linkage: once a fault with `link_to` has slipped `link_threshold` m,
  its trace is joined to that of the other fault: where the two overlap along
  strike, a breaching segment runs across the relay ramp from the tip of one
  to the tip of the other. The joined fault keeps the keys of the linking
  fault (slip rate, time curve, taper over the joined length, ...) and the
  other fault stops. The hanging walls must be on the same side, and neither
  trace may lie wholly inside the other along strike. The log gives the time
  of the link. A longer fault usually slips faster: raise `time_curve` after
  the link (example 26). The accumulated slip is not carried over by
  `continue_from`.
- A run that continues an earlier result needs `TECTONICS` in that result.
- Lateral motion (`lateral = true`): the horizontal motion of the rake
  (heave, opening·slip, and the strike-slip part) moves the sediment
  columns, half of it with the hanging wall and half the other way with the
  footwall, tapered like the vertical motion and decaying with
  `lateral_decay`. Each column carries the motion it has not made yet and
  moves by whole cells once that reaches them, keeping its elevation (the
  vertical motion is then added where it arrives). Sediment is kept, each
  grain size by itself: a node no column reaches (a gap that opens at a
  releasing bend, or by heave at a fault) is filled by stretching the column
  behind it, and the two share its layers, each half as thick; where columns
  converge (a restraining bend, a thrust, motion decaying away from the
  fault) the node keeps the column arriving closest to it, and the layers of
  the others join its layers of the same age. Beside a line oblique to the
  grid the columns are counted along the line: a place (the column of the
  grid for a line nearer to the x direction, the row for one nearer to y)
  and the number of cells from the line. Motion along the line changes the
  place alone, so it thickens and thins nothing, and only what closes or
  opens the line changes the number: a whole row of cells along that piece
  of the line joins or is stretched at once. Ground that is pushed against
  the line stops there and keeps the part of its motion along the line.
  A column is within about one and a half cells of where its motion takes
  it. This holds for a trace that runs one way in x or in y; each column is
  counted from the nearest lateral fault. With `stack_thrusts`, and for a
  trace that turns back in both x and y, x and y are rounded by themselves,
  which beside an oblique line heaps and thins the layers cell by cell.
  Motion that decays away from an oblique line (`lateral_decay` above 0)
  does the same, often strongly and over a wide belt: there use rigid
  blocks (0) or a line along the grid or at 45 degrees to it. Lateral
  faults that meet at an angle away from the grid are not tested. So ground
  that opened late has hardly any old sediment. The ground keeps its height in both cases: rock
  takes the place of the sediment that thinned, or makes room for what
  joined, and only the vertical motion moves the ground (stretching thins
  layers: McKenzie 1978; halves, and the height kept, are ASSUMED). A hill of
  rock is therefore still drawn out or cut short at a bend. Where a block
  moves in over the edge of the grid whole columns are copied in; where one
  moves out its columns leave. The log gives both with the balance of the
  lateral motion, tested for each sediment. A column never crosses a lateral
  fault. Motion below half a cell over the run moves nothing: with 100 m
  cells, a normal fault at 1 m/ka and 60° dip opens only 50 m in 100 ka. The
  log budget shows the
  volume moved; the result gets `HORIZON_SHIFT`, `HORIZON_DX` and
  `HORIZON_DY` (section 5). The motion not yet made is not carried over by
  `continue_from`.
- Profiles (`profile`) shape the vertical motion across the fault; all use
  the throw, taper and slip of the decay profile:
  - `"decay"`: hanging wall and footwall motion decay as
    exp(−distance/decay).
  - `"inclined_shear"`: a listric fault, dip `dip` at the surface,
    flattening exponentially into a detachment at `detachment_depth`
    (depth(x) = D (1 − exp(−x tan(dip)/D))); the hanging wall collapses by
    simple shear along lines at `shear_angle`, so its subsidence at a
    point is the throw times the fault slope (relative to the surface dip)
    where the shear line through it meets the fault: largest at the fault,
    fading over about D/tan(dip) (a rollover). With `shear_angle` 90 it is
    the decay profile with `hw_decay` = D/tan(dip). The footwall keeps the
    decay profile.
  - `"trishear"`: a fault whose upper tip lies at `tip_depth`, with a
    triangular zone of distributed shear (apex `trishear_angle`, centred on
    the fault) above the tip (linear velocity field); the ground over the
    zone folds (fault-propagation fold) instead of breaking. Outside the
    zone the hanging wall moves rigidly (with the hanging-wall decay) and
    the footwall keeps the decay profile. The trace is where the fault
    would reach the surface; the tip lies `tip_depth`/tan(dip) from it on
    the hanging-wall side.
  - `"elastic"`: the surface displacement of a rectangular dislocation in
    an elastic half-space (Okada 1985, Poisson's ratio 0.25), the fault
    running from `tip_depth` to `bottom_depth` along the trace; with a
    taper the trace is cut into 40 patches, each with the slip of its
    middle. Gives footwall uplift and hanging-wall subsidence from one
    formula; `hw_decay`, `fw_decay` and `fw_ratio` are not used, and the
    lateral motion (with `lateral`) is the elastic one too.
  - `"fault_bend"`: a flat–ramp–flat thrust: the sheet slides along a
    lower flat at `detachment_depth`, up a ramp of dip `dip` and onto an
    upper flat at `flat_depth` (0: the ramp reaches the surface). Ground
    over the ramp rises by sin(dip) per m of slip: on the hanging-wall side
    between the surface ends of the two axial surfaces, at
    `flat_depth`·k and `detachment_depth`·k from the trace, with
    k = cot(dip) + tan(dip/2); elsewhere it does not move vertically. With
    `lateral` the sheet moves 1 m per m of slip on the flats and cos(dip)
    over the ramp, so the uplifted ground is carried off the ramp toward
    the foreland (a flat-crested anticline with a back limb and a forelimb
    that moves forward); with `flat_depth` > 0 the footwall side of the
    trace is part of the moving sheet too.
  - `"detachment_fold"`: a fold over a detachment at `detachment_depth`
    with no fault reaching it: the crest (the trace) rises by
    detachment_depth / `fold_width` per m of shortening (conservation of
    area), falling off as a cosine to nothing at `fold_width` on either
    side. With `lateral` the limbs move toward the crest by half the
    shortening each.
  - `propagation` (trishear, elastic; blind faults): the tip rises by
    P/S × slip × sin(dip) as the fault slips, until it reaches the
    surface. The tip depth is not carried over by `continue_from`.
  - The vertical motion is the same for all layers of a column (a fold
    shows in the growth strata deposited over it), unless
    `[structure] fold_layers = true`: then the faults whose profile
    changes with depth (inclined shear, trishear, fault bend, detachment
    fold) move each buried layer by their displacement at its depth. At
    depth d the fault is the same with its tip, flat and detachment d
    shallower and its trace d/tan(dip) toward the hanging wall (the trace
    of a detachment fold stays); below the detachment nothing moves.
    Displacements are computed every `fold_depth_step` m (default 100) and
    interpolated. Each layer thickens or thins by the difference of the
    displacement at its top and base, and the horizons (`HORIZON_SHIFT`)
    move by the displacement at their depth less that of the surface, so
    the older beds, nearer a blind tip, fold more tightly than the growth
    strata above them.
- Thrust sequence (`[thrust_sequence]`): of the faults listed, one at a
  time slips (the others rest, whatever their `time_curve`; the faults not
  listed slip as usual). With `rule = "slip"` each slips `slip` m in the
  order listed, then the next takes over (the last one goes on); list them
  hinterland to foreland for a forward-breaking sequence, foreland to
  hinterland for break-back, and a fault again later in the list to make
  it slip out of sequence. With `rule = "taper"` the faults are listed
  hinterland to foreland and the wedge grows by its critical taper: the
  crest of a thrust is where its uplift per m of slip is at least half the
  largest, its height the mean surface there. When the slope from the
  highest crest to the crest of the next thrust ahead reaches
  `critical_taper` (degrees), that thrust starts; when the slope from the
  highest crest to the front falls below it (the wedge is eroded or
  subcritical), the thrust behind the front with the lowest crest slips out
  of sequence and thickens the wedge; else the front thrust slips. The log
  reports each change. Not carried over by `continue_from`.
- Thrust stacking (`[structure] stack_thrusts = true`, with `lateral`
  thrusts): a fault with a reverse rake carries its hanging wall over the
  footwall instead of stopping the columns at the trace. The columns that
  cross the trace keep moving with the sheet, so the sheet covers its
  footwall by its heave; each footwall column it covers is buried: its
  sediment thickness (above the basement) is added to `FAULT_BURIED` at
  its node, the repeated section under the sheet, and leaves the layers (in
  the balance of the log it goes out). A thrust that does not
  slip is crossed by the columns another fault moves, burying nothing.

Examples: `15_halfgraben_lake` (normal fault), `16_thrustfront_wedge` (thrust
with tectonics), `17_releasing_bend_trough` (lateral motion past a
releasing bend), `26_relay_ramp_rift` (two overlapping faults that link, structure at
the start of each step in two sub-steps), `28_offset_fan_belt` (dextral
fault moving the columns as rigid blocks), `29_listric_rollover_delta`
(inclined shear), `30_blind_thrust_fold` (trishear with tip propagation),
`31_footwall_uplift_gulf` (elastic dislocation), `32_fault_bend_piggyback`
(fault bend with the sheet moving), `33_detachment_fold_growth` (detachment
fold), `34_thrust_range_foreland` (fault bend eroded by stream power),
`35_thrust_load_foredeep` (fault bend loading a flexed plate),
`37_critical_taper_wedge` (thrust sequence by critical taper),
`38_trishear_folded_layers` (folding of buried layers),
`39_thrust_stack_repeat` (thrust sequence by slip and thrust stacking).

## 4b. Flexure and thermal subsidence

Both lower (or raise) the surface through `TECTONICS`, like `[[tectonics]]`,
at the end of each step after the faults; they are regional subsidence, the
sediment does not see them until the next step.

- **Flexure.** A thin elastic plate over a fluid mantle carries the change of
  load since the start of the run, q = g (ρs Δh + ρw ΔD + ρt ΔT): Δh is the
  net deposit (the surface less the initial one, so erosion unloads), ΔD the
  change of water depth below the sea level of the step and ΔT the
  structural uplift (tectonics and faults, without the flexure and thermal
  subsidence) with ρt = `tectonic_density` (default 0: no load). With
  `tectonic_density` (about 2600 kg/m³) thrust sheets and folds load the
  plate, which bends down under and in front of them (a flexural foreland
  basin, with a small bulge beyond), and the subsidence of normal faults
  unloads it. Its deflection w
  (positive down) solves D ∇⁴w + ρm g w = q with D = E Te³ / (12 (1 − ν²)).
  The flexural parameter α = (4D / (ρm g))^¼ (Te 1 km: about 5 km; 5 km:
  about 18 km; 20 km: about 50 km) sets how far a load is spread; Te = 0
  gives local (Airy) isostasy, w = q / (ρm g). The load beyond the grid does
  not change. Relief that stands at the start is taken as already carried:
  where it later moves away or wears down the plate rebounds, from a ground
  that was never bent. If the starting ground is drawn without that bend,
  put it in with `[[tectonics]]` in the first step (example 88). The plate is solved on its own grid: the model grid with a
  margin of 4α on each side, cells of at least α/16 and at most 160 nodes a
  side (coarser for a stiff plate under a large model), factorised once.
  The water load uses the depth at the end of the step before, so a basin
  that deepens fills with water over a few steps (each step adds ρw/ρm of
  the one before). The log gives D, α and the plate.
- **Thermal subsidence** (uniform stretching): after rifting with stretching
  factor β ended at t0, S(t) = E0 r(β) (1 − exp(−(t − t0) / τ)), with
  r(β) = (β/π) sin(π/β). E0 = 3200 m is the subsidence of a water-filled
  basin; with `[flexure]` the default is that of the bare plate,
  3200 (ρm − ρw)/ρm, since the plate then adds the water and sediment loads
  (with the flexure densities). The rate is at most E0/τ, about 0.035 m/ka
  with flexure: over a run of 100 ka it gives metres, not tens of metres.
- A run with either needs no `[[tectonics]]`; the results write `TECTONICS`
  (minus the sum of the two, plus any other tectonics) and the cumulative
  `FLEX_DEFLECTION` and `THERMAL_SUBS` (m, positive down) of each step.
  `continue_from` carries both on: the flexure of the new run is that of
  the load change since its start, added to the deflection of the result
  (the plate is linear); `rift_end` is an absolute time.

Examples: `27_flexural_sag_delta` (Te 1 km, β 1.2 to 2.2, 2 Myr after
rifting), `35_thrust_load_foredeep` (Te 500 m, a thrust sheet as the load).

### General plate

The plate above has one Te, open sides and is solved every step. Any of
the keys below solves it instead as a general plate: the thin-plate
equation ∇²(D ∇²w) − (1 − ν) ♢⁴(D, w) + ρm g w = q with a D that varies
from node to node, in the energy (variational) form of van Wees and
Cloetingh (1994), on a banded matrix factorised by Cholesky. With one Te
and open sides it gives the plate above (within 0.6 %).

```toml
[flexure]
elastic_thickness = "maps/te.grid"   # m: a map of Te (or a number)
west_edge = "broken"                 # "open" (default), "broken", "fixed"
plate_spacing = 2000                 # m (default 0: automatic)
update_interval = 100                # ka (default 0: every step)
```

- **Te map.** `elastic_thickness` (or `plate_age`) may be a map; the plate
  takes it bilinearly. D = E Te³ / (12 (1 − ν²)) at each node, the cross
  terms with the mean D of the four nodes of a cell; Te = 0 is local
  isostasy at that node. A step from 2 to 8 km of Te agrees with the 1-D
  plate equation within 1.7 % (validation/plate_benchmarks.py).
- **Plate age.** `plate_age` (Ma at the start of the run; the plate ages
  with the run) gives Te as the depth of the `isotherm` in a cooling
  half-space (Turcotte and Schubert 2014, eq. 4.125):
  Te = 2 erf⁻¹(T/Tm) √(κ t), T the isotherm and Tm the
  `mantle_temperature` (both above the surface temperature), κ the
  `thermal_diffusivity`. The default 450 °C lies in the 300–600 °C band of
  most Te estimates of oceanic plates (Watts and Zhong 2000); at 80 Ma it
  gives 31.9 km (Hawaii 28 km, Oahu 30–32 km). Each change of load is
  carried by the plate of its time (the plate is refactorised at each
  update and the deflection of a load stays when the plate stiffens), so Te
  grows with the age at loading, as observed.
- **Edges.** `"open"` sides (the default) continue the plate over a margin
  of 4α beyond the grid, with no load there. A `"broken"` side ends the
  plate at the grid edge with no moment and no shear (a plate broken at a
  fault or a ridge): under a load at the edge it bends twice as far as a
  continuous plate (eq. 3.141: 2.00× here) with its forebulge nearer
  (3πα/4 against πα). A `"fixed"` side holds w = 0 at the grid edge. Two
  broken sides parallel to a load uniform along them make a cross-section
  (a line load: eqs 3.130–3.136 within 1.6 %). There are no periodic sides.
  The plate ends on the outer nodes, so on a broken side only half of the
  cell of an outer node lies on it (a quarter at a corner): these nodes
  count half in the bending, the mantle support and the load. An even load
  then bends a plate with four broken sides evenly by q / (ρm g), whatever
  the two node spacings (within 0.3 %). A load that stands on the edge
  nodes alone acts over half their cells.
- **Plate spacing.** The plate nodes are at most 160 a side, at least one
  cell apart and at most α/16 (α of the smallest Te); `plate_spacing` sets
  the spacing (m) instead. Broken and fixed sides need no margin, so the
  plate nodes then lie on the grid edge.
- **Update interval.** `update_interval` solves the plate every that many
  ka, with the load at the time (in between the deflection stays).
- The log line `Flexure (general plate)` gives the Te range, α, the edges
  and the plate.

Examples: `88_migrating_flexural_foredeep` (Te 25 km, broken south and
north sides, a moving thrust belt, the bend under the starting belt put in
by `[[tectonics]]`; within 1.4 % of the 2-D solution).

## 4b2. Horizontal motion

`[[horizontal_motion]]` moves the ground sideways: within each window, from
`start` to `end` (ka), each node moves `east` and `north` metres over the
window (a number for the whole grid or a map; negative west and south),
evenly in time. A step takes the share of each window it overlaps.

```toml
[[horizontal_motion]]              # the north block, 34 m/ka east
start = 0                          # ka
end = 10                           # ka
east = "maps/motion_east.grid"     # m over the window
```

- The scheme is semi-Lagrangian (Staniforth and Côté 1991): each node takes
  the whole column (record, facies, classes, horizons) of the node its
  ground came from, found by iterating the departure point back along the
  motion; the part of a cell not yet moved is carried from step to step,
  so 0.3 cell per step moves 3 cells in 10 steps.
- Columns keep their thickness: the tectonic and flexural displacement
  (`TECTONICS`) stays with the grid, the plate under the moving ground.
- Where the departure lies beyond the grid, the node takes the edge column
  (the upstream side fills the gap). Where motion converges (a thrust
  front) the columns no node takes leave the record; they are counted in
  the `lateral motion` row of the budget in the log. They are not stacked:
  for vertical motion use `[[tectonics]]` or `[[fault]]`.
- The log gives `Horizontal motion: N window(s)`; the results give the
  offset of each written surface, `HORIZON_DX` and `HORIZON_DY` (as with
  lateral fault motion).

Examples: `87_strike_slip_offset_drainage` (a dextral fault offsets a
drainage net 340 m in 10 ka), `88_migrating_flexural_foredeep` (a thrust
belt moves 200 km over its foreland).

## 4c. Stream power

`[stream_power]` erodes the land by rivers that every land node feeds:
rain (`runoff`, m/a) runs off each node above sea level, so the discharge Q
(m³/s) of a node grows with its drainage area. The water runs along the
steepest path; depressions are filled to their spill level for the routing
(the water runs on through lakes, where the load settles), and it drains to
the sea (over the grid edges only if the grid has no sea). Each node is
lowered by the detachment-limited incision E = `erodibility` · Q^m · S^n
(m/ka; S slope), times `sediment_erodibility` where deposits lie on the
basement, solved implicitly down the flow paths (stable for long steps: a
node is not cut below its receiver). Where that would cut through the
deposits of a node and the rock under them has another factor, the deposits
are cut first at their rate and the rock then at its own rate for the time
that is left (the time for the deposits, from the same implicit formula:
thickness / (their rate x the drop left above the receiver at their base,
to the power n)). The cut is at most to the transport capacity
`transport` · Q · S · time (m³, time in ka) of its load. The eroded basement
gives the basement fractions. Above its capacity the flow deposits,
the least mobile grains first (section 4z3); at the sea the coarse grains
fill the water next to the entry and the fines spread as a plume (`plume_length`), as in sheet flow.
The step is cut into increments of at most 1 m of erosion or deposition.

Dispersion smooths the valleys away if it is strong on land: the examples
give it a small multiplier above sea level. Run after sheet flow in each
step; the log lists the parameters and the budget the volume brought to the
sea and carried over the grid edges (including the plume).

Orographic rain: the runoff of a land node is multiplied by
(1 + `rain_gradient` · h / 1000) · (1 + `windward_factor` · S), each factor
0 at least, h its height above sea level (m) and S the slope of the ground
along the direction the wind blows to (wind from `wind_azimuth`, degrees
clockwise from north): rain grows by `rain_gradient` per km of height,
slopes facing the wind get more and slopes in their lee less.

Examples: `34_thrust_range_foreland` (a range rising over a thrust ramp,
cut into valleys, its debris building fans and the coast),
`35_thrust_load_foredeep`, `36_orographic_range_rain` (wind from the east:
the windward front is cut faster), `37_critical_taper_wedge`.

## 4d. Hillslope diffusion

`[hillslope]` moves the ground of the land down the slopes by soil creep
and slope wash, apart from the rivers (`[stream_power]`) and from the
dispersion, which also acts under water and is usually kept small on land.
Between a land node and each lower neighbour (four neighbours) the flux per
m of width is q = `diffusivity` · S (m²/ka), or, with `critical_slope` Sc,
q = `diffusivity` · S / (1 − (S/Sc)²): the flux grows fast as the slope
nears Sc (the ratio is held below 0.95), so slopes hardly steepen beyond
it. Ground leaves land nodes only; nodes under the sea receive it and keep
it. The step is split so that the explicit scheme is stable. The ground
taken carries the composition of the eroded layers (the basement supplies
its fractions) and is laid down where it arrives; nothing crosses the grid
edges. It runs before stream power in each step (its row in the surface
budget is `hillslope`). Typical diffusivities are 1 to 50 m²/ka.

Examples: `36_orographic_range_rain`, `37_critical_taper_wedge`.

## 4e. Slope failure

`[slope_failure]` lets ground that is steeper than it can stand fail as
slumps and debris flows, on land and under water. A node fails where the
ground is steeper than its critical slope, the mean of
tan(`critical_angle`) of the sediments weighted by the composition of its
top layer (sand stands steeper than mud). It loses the
ground above the critical slope, down to its deposits only, or into the
basement too with `bedrock = true` (failures thinner than 1 cm are
ignored). The failed mass runs out down the steepest descent while the
ground is steeper than `runout_angle`; where it is gentler, each node is
filled until its slope reaches `runout_angle` and
the rest moves on, so the mass comes to rest as a lobe. With
`fine_diameter` > 0 the grains finer than it run on as a turbidity
current, the same way, down to `turbidite_angle`, and settle as a thin
sheet beyond the lobe. A scar steepens the slope above it, so failure
retreats upslope: the nodes are visited from the highest down, in passes
that repeat until nothing fails (at most 100; the log warns when the limit
is reached). With `submarine_only = true` only nodes under the sea fail.
Nothing crosses the grid edges.

All angles are those of the true steepness of the ground, whatever its
direction to the grid. With a and b the heights of the lowest neighbours
along x and y, slope² = (max(z − a, 0)² + max(z − b, 0)²) / cellside² (Rouy
and Tourin 1992, as given by Sethian and Vladimirsky 2000,
doi:10.1073/pnas.090060097). The mass moves along x and y in the ratio of the
two drops, and what it is behind on one of them is carried along its path
(after Orlandini et al. 2003, doi:10.1029/2002WR001639). The debris of a round
cone on a flat floor is round within about a cell and a half (tests:
`validation/slope_failure_benchmarks.py`).

It runs after growth, last of the
transport processes, in each step (its row in the surface budget is
`slope failure`, with the volume moved, the number of node failures and
the part carried on by turbidity currents in the log), and
`SLOPE_FAILURE_MAP` holds the thickness each node lost (< 0, scar) or
gained (> 0, lobe or turbidite) in the step. Subaqueous critical angles
are about 30 to 35 degrees for gravel, 20 to 30 for sand and a few
degrees to about 10 for mud.

With `failure_depth` > 0 the critical slope is the mean of
tan(`critical_angle`) over the top `failure_depth` m of the column,
weighted by thickness (the basement too where the deposits are thinner),
instead of over its top layer: a slump cuts through a slab of that
thickness, so a thin drape of mud laid in the last step no longer sets
the angle of the ground under it. The depth is the thickness of the
failing slab; take it from the scars where they are measured. Cemented
carbonate slopes stand at 35 to 45 degrees (Grammer et al. 1993); give a
cemented sediment (`[cementation]`) that angle.

```toml
[slope_failure]
critical_angle = [30, 20, 8]  # degrees: gravel, sand, mud
runout_angle = 2              # debris flows stop on gentler ground
fine_diameter = 0.05          # mm: finer grains run on as turbidity currents
turbidite_angle = 0.3
```

Example: `40_fan_delta_collapse` (angles under an earthquake, one in each
step).

## 4f. Subaerial exposure and karst

`[karst]` dissolves the soluble sediments (the carbonates) of the ground
above the sea. The time each node spends above the sea in a step is
measured on the sea-level curve, at 10 levels through the step, so short
lowstands inside a step count. While exposed, the node loses `rate` m of
soluble sediment per ka (times `time_curve` at the middle of the step),
from the top down; the insoluble grains of the dissolved layers stay as a
residue. Insoluble sediment shields what is under it: dissolution stops
at the layer below `cover` m of insoluble sediment, so a clastic cover or
a thick residue (terra rossa) seals the surface. Only deposits dissolve,
not the basement. What is dissolved leaves the model in solution: the
budget row `karst` only lowers. It runs after slope failure, before
cementation (section 4m). `EXPOSURE_MAP` holds the time (ka) each node was
above the sea in the step and `KARST_MAP` the thickness it lost (m).
Karst denudation rates are about 0.01 to 0.1 m/ka, highest in humid
tropical climates.

```toml
[karst]
rate = 0.1      # m of soluble sediment dissolved per ka above the sea
soluble = [4]   # the carbonate
cover = 0.5     # m of insoluble sediment that seals the surface
```

Example: `41_karst_cycle_platform`.

## 4g. Tides

`[tide]` makes tidal currents from the tidal prism, erodes where they
are fast and lets the load settle where the water is quiet. The water
rises and falls by `range` m around the mean sea level every `period` h.
Each node under high water stores a prism, the water it takes between
low and high water.

**Current.** The prisms cross the grid to the sea in half a period. Friction
balances the slope of the water: |U| U ~ h^(4/3) grad(water level), with U
the mean velocity over half a period and h the mean water depth (Manning
friction; for tidal basins Rinaldo et al. 1999, Mariotti and Murshid 2018).
The friction factor does not change the flow. Deep places draw more water,
but only as far as the water around them can pass it on. The peak velocity
is pi/2 times U, at most sqrt(g h). The sea is the wet nodes on the grid
edges deeper than `open_depth` below the mean sea level; if there are none,
all wet nodes on the edges; if there are none either, the nodes deeper than
`open_depth`. All other nodes have a current, the deep ones too.
`open_depth` is an absolute depth (default 10 m, ASSUMED). In a bay shallower
than that a single deeper node on an edge is then the only way to the sea:
give a depth between the bay and the sea in front of it. The run says so when
more than half of the wet grid is shallower than `open_depth`. The mean depth
in the friction is at least 0.1 m (ASSUMED, not a key).

**Erosion.** Where the peak velocity u is above the critical velocity uc of
a sediment, the grains are eroded at `factor` × f × (u²/uc² − 1) m/ka (f its
fraction in the top `mixing_depth` of the bed), but not below the depth at
which the peak flow would just reach uc: the channels come to fit the prism
they carry. What the current leaves behind covers the bed: under
`mixing_depth` of it nothing more is taken in the step, so mud below sand
stays.

**Load.** The tide carries the load to and fro and spreads it: along the
current with the dispersion coefficient K = U² `period`/2, across it with
0.6 h u* (Fischer et al. 1979; u* = 0.05 U). On the grid K across is at
least K along / 25 (ASSUMED: a grid cannot hold a direction more closely).
`excursion` (m) limits the tidal excursion U `period`/2 that enters K along;
0, the default, sets no limit. The load settles where u is below uc, faster
for faster-settling grains: sand stays near the channels and mud builds the
flats up towards high water. The balance of spreading and settling is solved
as equations, not in passes: there is no cap, and `[stability]` does not act
on the tides.

**Limits of the settling rule.** The part that settles in half a period is
(1 − u²/uc²) × min(1, w `period`/2 / h), w the settling velocity. The first
factor is a cutoff of the kind of Krone (1962, not read), taken here at uc.
Newer work finds no such threshold: mud settles all the time, and Krone's
stress is the one at which fresh mud is taken up again (Winterwerp 2007, Proc.
Mar. Sci. 8, 209-226; first page read). The second lets a load settle at most
once in half a period. Both decide how much mud stays in an estuary: without
the second one, the share of the prodelta in example 06 falls from 26 to 8 %.
A trial with mud that settles all the time and is taken up again gave 7 to 9 %
there and depended on the time step, so it is not in the program. The
dispersion K matters more than either (NOTE.md of example 06).

**Sea edge.** At the sea nodes on the grid edges the load leaves the grid
with the tide: the water one node beyond the edge is clean. Land edges, dry
edges, and edges shallower than `open_depth` where a deeper one exists, stay
closed. What leaves is counted for each sediment in the balance of the run
and in the log line of the tides, and is the net of the budget row `tides`.
Load that finds neither quiet water nor a sea edge goes back to the bed it
came from. The loss grows as the edge lies nearer to the estuary: with
currents of 1 m/s fine mud travels tens of km, so leave room for the sea
deposits you want to see, and expect little of the mud to stay on a short
shelf.

It runs right after sheet flow. `TIDE_VELOCITY_MAP` holds the peak velocity
(m/s). Critical velocities are about 0.2 m/s for mud, 0.3 to 0.5 m/s for
sand and 1 m/s or more for gravel; tidal ranges above 4 m are macrotidal.
The current grows with the length of the estuary: an estuary of 10 km has
currents of a few tenths of a m/s with a range of 4 m, one of 100 km has
1 m/s and more. Channels have no banks that cave in or slopes that draw sand
back, so that in long runs with a large `factor` they stay one or a few
nodes wide and become too deep; add `[hillslope]` or a smaller `factor`.
Benchmarks: `validation/tide_benchmarks.py`.

```toml
[tide]
range = 4                          # m
factor = 0.02                      # m/ka
critical_velocity = [1.0, 0.35, 0.2]  # m/s: gravel, sand, mud
```

Example: `42_macrotidal_estuary`.

## 4h. Pelagic and hemipelagic rain

`[pelagic]` lays down the background rain of plankton tests and fine
clay from the water column. Under the sea every node gains, per ka,
`rate` m of the `composition` (the pelagic rain) and `hemipelagic` m of
the `hemipelagic_composition` at the shore, falling off as
exp(−distance / `shore_length`) with the distance to the nearest land
(a chamfer distance; with no land in the grid there is no hemipelagic
rain). Both are scaled by the water depth: none above `min_depth`, all
below `full_depth`, linear in between. The `carbonate` sediments of the
rain dissolve on the way down: their part falls linearly from all at the
`lysocline` to none at the `ccd`. Depths are at the mean sea level of the
step, and the rates are multiplied by `time_curve`. It runs after growth
and before slope failure. The rain is a source: the budget row `pelagic`
only gains. `PELAGIC_MAP` holds the thickness laid down in the step (m).
Pelagic rates are about 0.001 to 0.05 m/ka (1 to 50 m/Ma), hemipelagic
rates on continental slopes 0.05 to 0.5 m/ka; the CCD lies at about 4 to
5 km in today's oceans and was shallower in the past.

```toml
[pelagic]
rate = 0.03                   # m/ka
composition = [0, 0.2, 0.8]   # sand, clay, carbonate ooze
hemipelagic = 0.3             # m/ka at the shore
hemipelagic_composition = [0, 1, 0]
shore_length = 2500           # m
min_depth = 20                # m
carbonate = [3]
lysocline = 900               # m
ccd = 1400                    # m
```

Example: `43_pelagic_drape_ccd`.

## 4i. Organic matter (TOC)

`[organic]` gives the organic carbon content (TOC, weight %) of the
sediment laid down in each step, a source-rock indicator. The surface
water fixes `productivity` gC/m2/a (times `productivity_map` and
`time_curve`); the flux that reaches a floor under h m of water is
J = P / (0.0238 h + 0.212) (Suess 1980). The part of it that is buried
depends on the sedimentation rate S of the step (cm/ka) and on the
oxygen of the bottom water: with oxygen it is
`burial_max` · S² / (S² + `burial_rate`²), without it
`anoxic_efficiency` · S / (S + `anoxic_rate`), or the oxic part if that is
more. Floors laid down at less than `hardground_rate` keep none. The defaults
of these two, 1 and 0.2 cm/ka, are ASSUMED: no source was found for them.
Published work agrees that burial grows with the sedimentation rate (Betts
and Holland 1991, as cited by Tyson 2001; both not read). The bottom-water
oxygen (0 to 1, `OXYGEN_MAP`) is 0 between `omz_top` and `omz_bottom` m
of water and falls linearly to 0 in water trapped below the spill level
of its basin: none more than `stagnant_depth` m below it. The buried
carbon over the dry mass of the step's net deposit (`dry_density`) is
`TOC_MAP` (0 where nothing was laid down). It runs last in each step and
changes neither the surface nor the columns: the budget row `organic` is
zero. Typical values: open-ocean productivity 50–150, upwelling zones
250–500 gC/m2/a; TOC of oxic shelf muds 0.5–2 %, of anoxic basins 2–15 %.

```toml
[organic]
productivity = 250            # gC/m2/a
stagnant_depth = 100          # m below the sill: anoxic
```

Example: `44_silled_basin_source_rock`.

## 4j. Salt

`[salt]` puts a layer of salt under the model, `thickness` m thick under
`roof` m of overburden (numbers or maps), that flows as a viscous fluid
and moves the ground above it: salt-withdrawal minibasins under the
depocentres and diapirs and salt walls where the roof is thin. The
overburden b (`SALT_ROOF`) is the roof plus the net deposit since the
start of the run. The salt flows along the gradient of its head
φ = z − b + (ρo b + ρw w) / ρs (z the surface, w the water depth) as a
thin layer between fixed walls, q = −(ρs g h³ / 12 μ) ∇φ, with h the salt
thickness (`SALT_THICKNESS`) and μ the `viscosity`; the head at the start
of each step is smoothed over `load_spread` m, the bending strength of the
overburden, so the salt does not gather in bumps narrower than that. No
salt crosses the grid edges. The change of h raises or lowers the
surface and the layers above it: it is part of `TECTONICS` and of the
budget row of the structure, and runs after the faults and before the
thermal subsidence (any structure part turns on `TECTONICS`). Under a
sloping floor the salt also flows downslope (gravity spreading). The step
is cut into sub-steps short enough for the thickest salt; when more than
20000 are needed the run stops (raise the viscosity or use
`[structure] substeps`). Salt viscosities are about 1e17 to 1e20 Pa s;
young overburden is about as dense as salt (2000–2400 kg/m3), so a thin
roof and the load of the depocentres drive the flow. A run that
continues from a result with salt takes `SALT_THICKNESS` and `SALT_ROOF`
from it.

```toml
[salt]
thickness = "maps/salt.grid"  # m
roof = "maps/roof.grid"       # m of overburden at the start
viscosity = 1e17              # Pa s
load_spread = 500             # m
```

Example: `45_salt_withdrawal_minibasins`.

## 4k. Backstripping

`[backstrip]` (with `[compaction]`) takes the deposits of the run apart
after the last step. For the end of each step k it keeps the layers laid
down up to k (those still in the column at the end; what later erosion
took is lost, as in a well), strips the younger ones off and moves each
layer back up to the surface: it keeps its solid and takes the thickness
the `[compaction]` porosity law gives at its depth at time k
(`BACKSTRIP_THICKNESS`, the decompacted thickness S). With the mean
bulk density ρs of the column (grains of `grain_density` and pore water),
the column is replaced by water in local (Airy) isostasy:

Y = S (ρm − ρs) / (ρm − ρw) + W − ΔSL ρm / (ρm − ρw),

W the water depth at time k as the run had it (sea level less the
surface with its `TECTONICS`; negative on land) and ΔSL the sea-level
change since the start of the run. `BACKSTRIP_SUBSIDENCE` is Y less its
value at the start: the tectonic subsidence since the start (m, positive
down), what the basement would have done with no sediment load and no
sea-level change. It is the water-loaded subsidence: a driving
subsidence T (`[[tectonics]]`, faults, thermal) under local isostasy
gives Y = T ρm / (ρm − ρw), about 1.45 T. With `[flexure]` of an elastic
plate (Te > 0) the load is carried regionally, which a backstrip of each
column on its own does not see; erosion of the basement (an uplifted
footwall, a river valley cut into the upland) unloads the plate without a
record in the deposits. Both are left in `BACKSTRIP_SUBSIDENCE`, as in a
backstrip of real wells. The thickness of each layer is taken back
assuming it swells as it is unloaded, though the forward compaction does
not (`[compaction]`, section 1); with lateral motion of faults each
column is backstripped with the water depths of the nodes it was at.

```toml
[backstrip]
grain_density = 2650   # kg/m3, one value or one per sediment
mantle_density = 3300  # kg/m3
water_density = 1030   # kg/m3
```

Example: `46_backstripped_shelf_margin`.

## 4l. Bedrock units

`[[bedrock_unit]]` tables divide the rock under the deposits (the
basement) into units, such as a layer cake of sandstones and
shales or a granite body in schists. Each has a base, a number or a map
(m), in the frame of the rock: the elevation it had at the start of the
run, which uplift and subsidence (`TECTONICS`, faults, flexure) carry with
the rock. At each step, before the transport processes, the unit at a node
is the one with the highest base at or below the top of the rock there
(the surface less the deposits and the `TECTONICS`); where two bases are
equal the first listed wins. Below all bases the rock keeps the
`[sediments]` `base_fractions` (unit 0). A unit sets:

- `erodibility`: the factor on the `[stream_power]` (or
  `[landformDynamics.rivers]`, section 4u) erodibility of the rock where
  it crops out (deposits keep `sediment_erodibility`): above 1 a weak
  rock, below 1 a hard one, 0 a rock rivers do not cut (`[[channel]]`
  rivers know only this value: they cut rock of any factor above 0 alike,
  and they still cut the deposits on it). A rock of 0 is also left by
  turbidity currents (section 4z7) and by the events of
  `[highEnergyEvents]` on the shoreface and the land (section 4v; not by
  its inland floods): they take the deposits on it and no more. What the
  factor acts on is thus: stream power and the rivers of
  `[landformDynamics]` (as a factor), `[[channel]]` rivers, turbidity
  currents and coastal events (0 or not; values between 0 and 1 do not
  change them, no published basis for a scale). It does not act on
  `[[sheet_flow]]`, inland floods, hillslope diffusion, landform creep,
  slope failure with `bedrock = true`, tides, the waves and longshore
  currents, slope dispersion with `loose_basement = true` or wind with
  `loose_basement = true`: these take rock of any factor, 0 included;
- `fractions`: what it sheds when any process erodes it (stream power,
  `[[sheet_flow]]`, tides, slope failure with `bedrock = true`): one value
  per sediment, normalized.

The unit map is written as `BEDROCK_UNIT_MAP` (1, 2, ... in file order, 0
below all). The units are fixed in the rock: lateral motion of faults
does not move them, and the rock under a moved column is the unit at its
new node. The basement of `base_fractions` (unit 0, and units without
`fractions`) moves with the columns, as in a run without units. Without `[stream_power]` or `[landformDynamics]` a factor of 0
still keeps `[[channel]]` rivers, turbidity currents and coastal events out of
the rock, and any other factor has no effect; with none of these only the
fractions are used. The log says which it is.

```toml
[[bedrock_unit]]  # weak shale
base = "maps/shale_base.grid"  # m, at the start of the run
erodibility = 4                # x [stream_power] erodibility
fractions = [0, 0.1, 0.9]      # what it sheds

[[bedrock_unit]]  # hard sandstone below it
base = "maps/sand_base.grid"
erodibility = 0.15
fractions = [0.1, 0.8, 0.1]
```

Example: `47_cuesta_scarp_retreat`.

## 4m. Carbonate factories and cementation

**Factory presets.** `factory` in a `[[growth]]` group gives its
`level_curve` (factor vs elevation above sea level; tropical: the light
law) and `clarity_curve` (factor vs turbidity, m/ka) for one of the three
carbonate factories of Schlager (2003); curves the group gives itself
win. `factor` stays the group's own (typical maxima: tropical about 1
m/ka, cool-water 0.1-0.3, mud mound 0.2-0.5). For the tropical factory
`factor` is G_m of the light law; Bosscher and Schlager (1992) give
G_m 10-15 m/ka, I0 2000-2250 µE/m²/s, Ik 50-450 µE/m²/s and k
0.04-0.16 /m for reef growth, while over long times Schlager (1981)
finds about 1 m/ka. The presets are a starting point; wave energy is not
part of them (`energy_curve` is left to the run, its scale depends on the
waves).

| `factory` | Grows | `level_curve` | `clarity_curve` |
|---|---|---|---|
| `"tropical"` | photozoan reefs and shoals: light-dependent | the light law tanh(10 e^(−0.08 d)) at depth d (I0/Ik = 10, k = 0.08 /m, Bosscher and Schlager 1992): 1 at the surface, 0.72 at 30 m, 0.18 at 50 m, 0.001 at 115 m, 0 above sea level; given as a table every 0.125 m (numerical choice, ASSUMED: 0.25 m must also pass the tests, and 0.5 m did not) to where it is below 10⁻⁶ (the light keys of the group replace it) | 1 in clear water, 0.2 at 0.1 m/ka, 0 from 0.3 m/ka |
| `"cool_water"` | heterozoan skeletal sand: light-independent | 0.5 at 5 m, 1 from 15 to 40 m, 0.4 at 150 m, 0 below 250 m | 0.3 at 0.5 m/ka, 0 from 1.5 m/ka |
| `"mud_mound"` | microbial micrite: below the agitated water | 0 above 10 m, 1 from 50 to 120 m, 0.5 at 200 m, 0 below 300 m | 0.2 at 0.2 m/ka, 0 from 0.5 m/ka |

Each factory grows its own sediment (`sed_id`); a growth `map` can place
mud mounds on patches. A group's own `level_curve` replaces the factory's: a
`"tropical"` group that gives one grows by that curve, and uses the light
law only when the factory gives the level curve. The light keys, given
with a factory, replace its law the same way. A group with no
`level_curve`, light keys, factory or rules is a supply: it grows
`factor` × `map` × its time, energy and clarity curves at any height,
above sea level too.

**Growth and the speed of the waves at the bed.** `bed_speed_curve` of a
`[[growth]]` group multiplies its rate by a factor against the largest
orbital speed of the waves at the bed (m/s). It is not given by default, and
then nothing changes. It differs from `energy_curve`, which reads the power
the waves *lose* in a cell: that is almost nothing both in a sheltered lagoon
and on a deep reef front.

```toml
[[wave]]  # rare storms: with several groups the fastest waves count
factor = 7e-5
sources = [[90, 1.34, 9.1]]

[[growth]]  # Caribbean reefs (Graus and Macintyre 1989, fig. 1)
factor = 4.9
sed_id = 1
level_curve = [[-51, 0], [0, 1], [0, 0]]
bed_speed_curve = [[0.6, 0], [0.62, 1], [4, 1], [4, 0]]
bed_speed_slope = 30  # degrees
```

Graus and Macintyre (1989) give the limits of the zones of Caribbean reefs in
this speed: loose sediment covers the bed below about 0.6 m/s (0.62 m/s on
their p. 14; it changes with the period of the waves), corals build from
there to about 4 m/s, and faster water leaves a bare pavement. On slopes
steeper than the angle of repose of sediment (30 degrees) none stays, and
corals grow in slow water too: `bed_speed_slope` leaves the curve out (factor
1) there. The slope is that of the bed over two cells, so large cells do not
see short steep slopes. Both keys are general in form but have been tested at
one reef only (example 09).

- The speed is u = π Hs / (T sinh(k h)), linear waves, with Hs the local
  *significant* height after friction and breaking, whatever the rule of
  `[wave_fronts]`: where the waves leave the cell with `transport =
  "average"`, in the middle of the cell with `"shoreface"`. The paper does
  not say which height it means (ASSUMED: significant); the root-mean-square
  height gives speeds lower by √2. It is written as `WAVE_BED_SPEED` when a
  group has the curve; 0 on land.
- With several sources or `[[wave]]` groups it is the largest of all, whatever
  the share of the time they act: a rare storm counts in full.
- Just below the sea breaking limits the height to a part of the depth, so
  the speed falls with the root of the depth: from Hs = 0.8 h, u is 0.6 m/s
  at a depth of 0.23 m. A reef with the limits above stops there, and
  sediment has to fill the rest.
- The speed is that of the waves of the same (sub-)step, over the bed before
  (`"average"`) or after (`"shoreface"`) they moved sediment, and is kept
  while the bed grows in the step. A reef can so grow past the depth where
  the curve would stop it by what it grows in one step.
- `WAVE_HEIGHT` is the significant height with `"average"` and the
  root-mean-square height (Hs / √2) with `"shoreface"`; the amplitude of
  `sources` means Hs / 2 with the first and Hrms / 2 with the second.

**Growth over a step.** Growth is solved exactly, not in sub-steps
(STAGE6_SPECIFICATION section 4). The step is cut at the points of the
sea-level curve and of the time curves, and where a time curve changes by
more than 10 % of its largest value; in each piece the sea moves at a
steady rate and each time curve is taken at its mean over the piece. In
the water depth the growth law of every group is linear between its depth
points (the light law is a table every 0.125 m, ASSUMED), and between two points
the depth follows an exact exponential, so each cell goes from point to
point at the exact times. Where the law jumps (at sea level for the light law) and the flow on both sides points at the jump, the cell is held there; the groups then share the growth, which equals the rise of the sea, by the Filippov combination λ G(above) + (1 − λ) G(below), with λ set so that the total matches the rise. A surface that reaches sea level is held there
and grows with the sea (a reef keeping up); one that falls behind drowns
at the depth where growth no longer keeps up. A piece in which a time
curve changes is checked by step doubling: where the piece and its two
halves differ by more than 10⁻⁴ m (numerical tolerance, ASSUMED) at a cell it
is halved again, down to 10⁻⁶ of the step; reaching that without meeting
the tolerance stops the run with an error. The result does not depend on the step length
(within that tolerance) and groups growing together add up exactly. The
mud spread of `clarity_curve` (equation div(L² grad T) − T + R = 0, no
flow through the shoreline or the edge) is solved by conjugate gradients
to a relative residual of 10⁻⁸.

**Cementation.** `[cementation]` turns the grains of the sediments in
`from` into the cemented sediments in `to` (one each) near the surface:
marine cement in the top `marine_depth` m of the deposits while the water
is at most `marine_max_depth` m deep (where deposition is slow a layer
stays longer in the zone: hardgrounds), meteoric cement in the top
`meteoric_depth` m while the node is above the sea. The time a node spends
in each setting is measured on the sea-level curve (10 levels through the
step); over a time t the part 1 − e^(−r t) of the uncemented grains in the
zone is cemented (r the rate times `time_curve`), a layer partly in the
zone in proportion. Thickness and the surface do not change; the cemented
grains take the properties of their sediment: give it a large diameter so
that transport hardly moves it (a 10 m diameter is 16 times harder to move
than 1 mm carbonate sand), a low porosity in `[compaction]`, and list it
in `[karst]` `soluble` or not. `[[channel]]` rivers do not tell cemented
sediment from any other: they cut it like the layers around it, whatever
its diameter and mobility. It runs after karst. `CEMENT_MAP` holds the
thickness cemented in the step (m); `CEMENT_FRACTION`, written after the
last step, the cemented part of the deposit of each step at the end of
the run.

```toml
[sediments]
diameters = [2, 0.25, 0.02, 1, 1e4]  # mm; SED5: cemented carbonate
base_fractions = [0, 0.3, 0.7, 0, 0]

[[growth]]
factor = 1           # m/ka
sed_id = 4
factory = "tropical"

[cementation]
from = [4]
to = [5]
marine_rate = 0.02   # 1/ka
meteoric_rate = 0.05 # 1/ka
```

Examples: `48_carbonate_factory_ramp`, `49_cemented_platform_top`.

## 4n. Synthetic seismic and wells

`[synthetic]` turns the final sediment columns into velocity and density
after the last step and writes synthetic seismic (`[[seismic]]`, SEG-Y)
and synthetic wells (`[[well]]`, LAS) into the folder of the result
(`sedarch/model/synthetic.py`, `sedarch/io/seismic_files.py`). It does not
change the run or the result file.

Each layer of a column (one per step) gets:

| Property | From |
|---|---|
| porosity φ | mean over the layer of φ0·e^(−z/c), z the depth below the final surface, φ0 and c the thickness-weighted means of its sediments (`porosity`, `decay_length`, by default those of `[compaction]`; without `decay_length` φ = φ0) |
| matrix velocity Vm, grain density ρm | Vm: harmonic (time-average) mean of the sediments' `matrix_velocity`; ρm: their mean, both weighted by thickness |
| density | ρ = φ ρf + (1 − φ) ρm |
| P-wave velocity | Raymer–Hunt–Gardner V = (1 − φ)² Vm + φ Vf up to φ = 0.37; Wood's suspension 1/(ρV²) = φ/(ρf Vf²) + (1 − φ)/(ρm Vm²) from φ = 0.47; slowness linear in φ in between (Raymer et al. 1980) |

The acoustic impedance is I = ρV and the reflection coefficient at the top
of a layer R = (I_below − I_above)/(I_below + I_above): the sea above the
deposit (on land the first layer itself, no reflection), the basement
(`basement_velocity`, `basement_density`) below it. The two-way time t is
counted from `datum`: `replacement_velocity` above sea level, the fluid
velocity in the water, then the layers (2h/V each). A trace is Σ R·w(t −
t_R) with the zero-phase Ricker wavelet w(s) = (1 − 2(πfs)²)·e^(−(πfs)²)
placed at the exact time of each interface: normal incidence, no
multiples, no transmission loss, no attenuation. Layers thinner than about
a quarter of the wavelength (V/4f) are not resolved, as in real seismic.

```toml
[synthetic]
matrix_velocity = [5500, 5500, 3500]  # m/s: gravel, sand, mud
grain_density = [2650, 2650, 2700]
basement_velocity = 2400
basement_density = 2100
frequency = 250                       # Hz (high-resolution shelf seismic)
sample_interval = 0.25                # ms
well_step = 0.1                       # m

[[seismic]]                           # a west-east line
file = "dip_line.sgy"
y = 5000

[[well]]
name = "W3_slope"
x = 14000
y = 5000
```

**SEG-Y** (revision 1): 3200-byte textual header (40 lines, EBCDIC) with
the wavelet, sampling, datum and the header bytes used; 400-byte binary
header (sample interval in µs, samples per trace, format 5 = IEEE float,
metres); then per trace a 240-byte header and its samples, all
big-endian. Trace header bytes (from 1): 1–8 trace sequence, 9–12 and
189–192 inline = grid row (1 = south), 13–16 and 193–196 crossline = grid
column (1 = west), 21–24 CDP, 45–48 surface elevation (scalar −100 at
69–70), 73–88 and 181–188 world X and Y (`XORIGIN`, `YORIGIN`, `ROTATION`;
scalar −100 at 71–72), 115–118 samples and interval. Any seismic program
(e.g. OpendTect, Python `segyio`) reads it.

**LAS** (2.0): depth below the final surface every `well_step` metres down
to the basement. `~Well` gives `WELL`, `X`, `Y` (world), `BASE` (deposit
thickness, m), `TBASE` (two-way time of the basement, ms), `DATUM` and
`SEA` (final sea level). Curves: `DEPT` (m), `ELEV` (m), `TWT` (ms),
`AGE` (ka, the end of the step that laid the layer down; null for the
layers of a run continued from), `PHI`, `VP` (m/s), `RHOB` (kg/m3), `AI`
(10³ kg/m²/s), `SYN` (the synthetic trace at that time: a well tie), and
`SED1`… (fraction of each sediment), with `[provenance]`
`PROV_<NAME>` (fraction from each source, section 4o) and, with
`[[facies]]`, `FACIES` (the class of the layer, section 4p; `~Well`
then lists the classes as `FAC1`, `FAC2`, ... with their names) and,
with `[paleoEnvironment.classes]`, `ENV_CLASS` (the environment of the
layer, section 4z). Null:
−999.25.

Example: `52_synthetic_seismic_margin`.

## 4o. Provenance

`[provenance]` tags the sediment with where it came from
(`sedarch/model/provenance.py`). Every place sediment enters the model is a
source with a name:

| Source | Default name | Sediment |
|---|---|---|
| the basement | `basement` | the basement (`base_fractions`), the initial deposits and all that is eroded from them (by any process) |
| each channel source | `channel1`, `channel2`, ... | the sediment of its row of `sources` |
| each `[[growth]]` group | `growth` | the sediment it grows |
| the pelagic rain | `pelagic` | the pelagic and hemipelagic rain (`[pelagic]`) |
| the carbonate made in place | `growth` | what `[[paleoEnvironment.producer]]`, their lime mud and `[[carbonatePlatform.factory]]` make; soil keeps the source of the sediment altered; platform sediment broken down and moved again counts to this source |
| each `[[bedrock_unit]]` | the basement name | what the unit sheds when eroded (a named unit needs its own `fractions`) |

Sources with the same name are one source: `channel = ["axial",
"footwall", "footwall"]` makes two sources of three channel sources.
Sheet flow, stream power, hillslope diffusion, slope failure, tides and
the other processes have no source of their own: they move what they
take up, with its names.

Each grain class is carried as one copy per source (copy t of class k is
sediment k·g + t of the columns, g the number of sources). The copies of
a class have the same diameter and every setting of the class
(compaction, cementation, critical angles and velocities, synthetic
rock properties, ...); the processes move them together and split them
in proportion, so the run is the run without `[provenance]` to roundoff
(processes that pick channel paths or flow routes from the surface,
sensitive to roundoff, may differ a little in detail).

```toml
[provenance]
basement = "bedrock"                 # the basement and what is eroded
channel = ["axial", "footwall", "footwall", "dipslope"]
```

The result keeps the sediments of the run (`SED1`, ... summed over the
sources) and adds, with every step, `PROV_<NAME>` (the name in capitals):
the part of the deposit of the step (the top layer; where the step left
none, the topmost layer with sediment) that came from the source; the
parts sum to 1. The log lists the sources at the start and, at the end,
the volume (km3) and part of the deposit from each. Synthetic wells log
`PROV_<NAME>` with depth (section 4n), and a `[[measure]]` may count
only some sources (`sources`, section 7).

Example: `53_rift_provenance_fans`.

## 4p. Facies, net-to-gross and net bodies

`[[facies]]` tables class the deposit by user rules
(`sedarch/model/facies.py`). At the end of every step the deposit of the
step at each node (all the layers the step added) gets the first class,
in file order, whose rules it meets:

| Rule | Holds when |
|---|---|
| `water_depth = [min, max]` | sea level less the surface at the end of the step (m) is in the range (negative: above sea level) |
| `sediments = [...]`, `fraction = [min, max]` | the part of the deposit made of those grain classes is in the range |
| `thickness = [min, max]` | the deposit of the step (m, as compacted at the end of the step) is in the range |
| `environments = ["reef", ...]` | the environment class of the node in the step (`ENV_CLASS`, section 4z) is one of these |

A class without rules always holds (a catch-all for the last class). A
deposit that meets no class, and a node where the step left none, gets
class 0. The class stays with the layer for the rest of the run: it moves
with the columns (lateral motion of faults), is not changed by later
compaction or partial erosion, and goes when the layer is eroded away.
With `[provenance]` the rules count the grain classes summed over the
sources. Layers of a run continued from keep the class of their `FACIES`
map, read as a class of this run file (give the same `[[facies]]` tables);
without that map they are class 0. The classes only
read the run: the result is the run without `[[facies]]` plus the maps
below.

```toml
[[facies]]
name = "shoreface"
water_depth = [0, 10]       # m below sea level
sediments = [1, 2]          # gravel and sand
fraction = [0.5, 1]
net = true                  # a reservoir facies

[[facies]]
name = "offshore_mud"       # no rules: everything else
```

Classes with `net = true` are the net facies. After the last step their
layers are joined into bodies: two net layers touch when they follow each
other in a column (empty layers between them do not part them) or lie in
neighbouring columns (west-east or south-north) and overlap in elevation
(sand against sand across a fault counts). The bodies are ranked by
volume.

Written with every step: `FACIES`, the class of the deposit of the step
(0: none). After the last step: `NET_TO_GROSS` (net thickness / deposit
thickness, 0 where there is no deposit), `NET_THICKNESS` (m),
`CONNECTED_FRACTION` (the part of the net thickness at the node that is
in the largest body; 0 where there is no net) and `NET_BODY` (one grid
per step: the rank of the body of the deposit of the step, 1 the largest;
0 not net). The deposit is everything above the basement, the layers of
a continued run included. The log gives the volume (km3) and part of the
deposit of each class, the net volume and net-to-gross, the number of
bodies (and how many hold 1 % of the net or more) and the volume and part
of the net of the largest. Synthetic wells log `FACIES` with depth
(section 4n).

Example: `54_shoreface_facies_cycles`.

## 4q. Checkpoints and restarts

A `[checkpoint]` table writes the full state of the run at chosen steps,
and `python -m sedarch --restart` continues the run from it
(`sedarch/model/checkpoint.py`):

```toml
[checkpoint]
every = 15         # after steps 15, 30, 45, ...
times = [100]      # and after the step that ends at 100 ka
keep = "all"       # "last" (default): only the newest is kept
```

The checkpoint after step k is `<result>_<k>.ckpt` next to the result
(`output/result_15.ckpt` for `output/result.gridb`). It holds the sediment
columns, the surface and every map of the state, and the state each
process carries from step to step: channel paths and the loads they hold,
fault slip, linkage and the traces of linked faults, thrust sequence,
flexure, salt thickness, horizons, facies classes, budgets, the record
of the explicit schemes (section 4r) and the grain-class constants of the
run. It also holds the length of the result
file written up to it and a hash of those bytes. A restart with a larger
`step_count` sets the run up for the longer time, so the grid of the
flexure plate may differ from that of a run made that long at once, or
from the one before the stop. Writing checkpoints does
not change the result. A checkpoint is about the size of the sediment
columns, so it grows with the steps (85 to 187 MB in example 55). It is
written to a temporary file and renamed, so a stopped run leaves no
broken checkpoint.

```
python -m sedarch --restart output/result_30.ckpt run.toml
```

reads the run file, builds the set-up as a new run would, and checks:

- the run file and `--set` values are the ones that wrote the checkpoint;
  only `[time]` `step_count`, `[checkpoint]` and `output` may differ;
- the run has at least as many steps as the checkpoint;
- the result file starts with the bytes written up to the checkpoint;
- the initial state is the one at the start of the result, which catches
  a changed map or curve file that the run reads;
- the checkpoint is whole (its length and a hash of its content).

Any of these failing stops the run with a message, and nothing is
changed. Otherwise the result file is cut back to the checkpoint and the
run goes on from the next step. The result and the files written after
the run (wells, seismic, exports) are byte for byte those of the run
without a stop. A larger `step_count` continues a finished run, from its
last checkpoint, to a later time: the same as a run with that many steps
from the start. The result file and its checkpoints may be moved together
(`--set output=...` for the new place).

The checkpoint file is binary, little-endian, with a 60-byte header:

| Bytes | Content |
|---|---|
| 8 | `SEDARCKP` |
| 4 | version (4) |
| 8 | fingerprint of the run file (a hash of its keys and values after `--set`, without `step_count`, `[checkpoint]` and `output`) |
| 4 | step k (int32) |
| 4 | time at the end of step k (ka, float32) |
| 8 | length of the result file at the checkpoint (bytes) |
| 8 | hash of those bytes |
| 8 | length n of the state (bytes) |
| 8 | hash of the state |
| n | the state: the objects of the run (a Python pickle, read back only as sedarch, numpy and plain Python objects) |

The hashes are 8-byte BLAKE2b.

A checkpoint of version 3 or older was written by the run loop before
stage 7 (sub-steps, times and sea levels worked out another way), and one
of version 2 or older holds the sediment in another form. Both are refused
with a message; the run can be made again from the start. The result of such a run can still be continued
with `continue_from`.

Limits: a restart needs the same version of sedarch, as the state holds
its objects as they are. Input
files are checked only through the initial state they give: a change
that leaves it the same (a curve point after the checkpoint, for
example) is not seen. `--restart` takes one run file, and not with
`--ensemble`.

Example: `55_gulf_rift_checkpoints`; `examples/check_examples.py` lists
the checkpoints of a run and checks their headers.

## 4r. Stability of the explicit schemes

The explicit schemes split each step into increments (sub-steps or
passes) to stay stable. Every run records, per scheme, how many each call
needed and used, and the log ends with a table and warnings
(`sedarch/model/stability.py`):

```
Stability of the explicit schemes (...):
  scheme               calls        most   number   limit  capped
  slope dispersion        40           4    0.981   1.000       0
  hillslope               40           1    0.008   0.250       0
  slope failure           40         100        -       -       3
WARNING: slope failure: 3 call(s) cut short by the cap of passes (first in step 4); ...
```

- `most`: the most increments (or passes) of one call;
- `number`: for the diffusions, the highest diffusion number D·dt/dx²
  of an increment for the fastest sediment, and `limit` its explicit
  limit: 0.25 for the five-point scheme of hillslope diffusion, 0.05
  for salt (a fifth of it, as the flow is non-linear). Slope dispersion is solved implicitly and is stable for
  any number; its `limit` is the number allowed, for accuracy
  (section 4z4);
- `capped`: calls that reached the scheme's cap before they were done.
  The caps: hillslope 2000 sub-steps, salt 20000 (above it the run
  stops with an error), sheet flow and stream power 500 increments,
  slope failure 100 passes. Growth is
  exact and has no cap: its row gives the pieces of the step as `most`
  and `exact` for `number`.
  For waves the cap is the number of times they can be computed again in
  a step, 10 000: a call is counted as capped when the bed changed by more
  than `max_change` before the waves could be computed again (section
  4z5). Nothing is cut short then.
  Slope dispersion has none.

Recording does not change the result. Hillslope diffusion takes
4 × its diffusion number over the step, rounded up, at least 5
increments, which keeps the number of an increment at most 0.25 (the
explicit limit: the scheme is stable and makes no new highs or lows); a
single pit or peak can still turn round by a little in an increment
above 0.2. `[stability]` changes the increments:

```toml
[stability]
diffusion_number = 0.2   # at most per increment (limit 0.25)
cap_factor = 15          # on every cap of increments and passes
on_limit = "warn"        # "stop": stop the run when a cap is reached
```

- `diffusion_number` (above 0): slope dispersion takes the sub-steps that
  keep the number of each at most this (default 1). Up to 0.25 it also
  holds for hillslope diffusion, which takes at least the increments that
  keep it (never fewer than without it); a higher value does not act on
  it, since it is not stable above 0.25.
  0.2 keeps a pit or a peak from overshooting (the five-point scheme
  turns a single pit or peak round above 1/5);
- `cap_factor` (1 to 1000, default 1): multiplies every cap above;
- `on_limit`: `"warn"` (default) writes the warnings at the end;
  `"stop"` stops the run after the first step in which a cap cut a call
  short, with a message naming the scheme, the step and the cap. The
  steps written stay in the result; the program ends with an error.

Without the table the run is the same as before, to the byte. The table
is part of the run file checked by a restart (section 4q); the record so
far is kept in the checkpoint. The channels have their own stable
increments (at most 0.25, one dimension along the path), growth is
solved exactly (section 4m), the tides are solved as a balance (section 4g),
and slope failure runs passes until the load has settled.

Example: `56_ria_stability_control`.

## 4s. Grain-class budget

The log of every run ends with the surface budget: how much each process
raised and lowered the surface. `[budget]` adds the budget of each grain
class: before and after each process of each step it sums the volume of
every class in the layers of every column above the basement (thickness
× cell area; the copies of a class from different sources, section 4o,
count as the class), and the difference is the change made by that
process.

```toml
[budget]
file = "output/budget.csv"   # relative to the run file
```

`budget.csv` has a row per step and process that ran in the step:

```
step,time_ka,process,SED1,SED2,SED3,all
1,2,"channels",39883.872,2793567.619,4642677.005,7476128.496
1,2,"waves",0.000,348133.342,522200.027,870333.369
```

`time_ka` is the end of the step, the changes are in m³ (3 decimals),
`all` their sum; process names are quoted (`"tectonics, faults"`). The
log ends with the totals of the run in km³ per process and class, their
sum and the change of the grid between the start and the end, which is
the same.

What a row means: the basement is not reduced by erosion (it is as
thick as needed), so sediment a process takes from it counts as a gain
of the process, and sediment it carries over an open edge as a loss. A
river row is thus its supply plus what it cut from the basement less
what left the grid; waves and dispersion gain what they take from the
old shelf; compaction loses volume (the solid stays, the pores close);
lateral motion of the columns gains or loses what moves over the edges.

The layers read from the result (the surfaces written at the end of
each step times the grain fractions) hold a little less: a node eroded
below its last surface and filled again within one step keeps a layer
that the surfaces do not show (1–2 % in example 58).

Without the table the run is the same as before, to the byte, and the
results are the same with it. The table is part of the run file checked
by a restart (section 4q): a checkpoint written with it keeps the totals,
and the restart keeps the rows of `budget.csv` up to the checkpoint and
writes the rest, the same bytes as the full run. In an ensemble
(section 7) each member writes `budget.csv` in its own folder.

Example: `58_shelf_sediment_budget`.

## 4t. Shoreline trajectory and systems tracts

`[sequence]` measures the shoreline of the whole grid at the start and
at the end of every step and names the systems tract of the step.

```toml
[sequence]
file = "output/sequence.csv"   # optional, relative to the run file
still_move = 50                # m (default: half a cell side)
```

The sea is the water (nodes below sea level) joined, by the four
neighbours of each node, to water at the grid edge; water not joined to
it (a lake, a flooded valley cut off from the sea) counts as land, and
when no water touches the edge all water is sea. The shoreline is the
contour of sea level between the sea and the land (marching squares).
In each step:

- the shoreline move (m, + basinward: regression) is the land gained
  in the step divided by the mean length of the shoreline at the start
  and at the end;
- the relative sea-level change at the shoreline (m) is the change of
  sea level less the mean uplift of the step (the change of
  `TECTONICS`) at the sea nodes next to the land at the start.

The tract of the step follows from both:

| tract | code | when |
|---|---|---|
| FSST (falling-stage) | 1 | relative sea level falls |
| LST (lowstand) | 2 | it rises (or stands) and the shoreline moves basinward by more than `still_move`, after a forced regression |
| TST (transgressive) | 3 | it rises and the shoreline moves landward by more than `still_move` |
| HST (highstand) | 4 | it rises (or stands) and the shoreline moves basinward by more than `still_move`, after a transgression (or at the start) |

and a still shoreline keeps the tract of the step before (HST in the
first step). The rules are those of `strat_analysis.py`, which applies
them to the shoreline along one section. Where the tract changes, the
base of the step is a key surface: BSFR (basal surface of forced
regression) into an FSST; SB (sequence boundary) out of an FSST, with
MRS (maximum regressive surface) when the next tract is a TST; MRS into
a TST otherwise; MFS (maximum flooding surface) out of a TST.

Maps of each step in the result (section 5):

- `ACCOMMODATION`: the accommodation made in the step (m), the change
  of sea level less the uplift of the node;
- `A_TO_S`: the accommodation over the deposit of the step, where the
  step left 1 cm or more (0 elsewhere): above 1 the deposit did not fill
  what was made, below 0 it was built while accommodation was lost;
- `SYSTEMS_TRACT`: the code of the tract (table above) where the step
  left 1 cm or more, 0 elsewhere.

`sequence.csv` has a row per step:

```
step,time_ka,sea_level_m,rel_sea_level_change_m,land_area_km2,shoreline_length_km,shoreline_move_m,tract,key_surface
24,48,-2.000,0.022,84.3200,12.427,-14.8,FSST,
25,50,-2.000,0.022,84.3200,12.496,77.6,LST,SB
```

`time_ka`, `sea_level_m`, the land area and the shoreline length are at
the end of the step; the key surface is at its base (`"SB, MRS"` is
quoted). A step without a shoreline (all land or all sea) has no tract
(`-`, code 0). The log ends with the number of steps and the volume
deposited in each tract and the key surfaces with their times.

The measures do not change the run: the result is the same with
`[sequence]`, plus its maps. The section is part of the run file checked
by a restart (section 4q): the checkpoint keeps the tract so far and the
table, and the restart keeps the rows of `sequence.csv` up to the
checkpoint. In an ensemble (section 7) each member writes its own
`sequence.csv`.

Example: `60_shelf_systems_tracts`.

### Dip sections and points

`[sequence]` can also measure dip sections and points every step, as in
the quantitative stratigraphic analysis of Ding et al. (2019):

```toml
[sequence]
sections = [[0, 7000, 300000, 7000]]   # m: [x0, y0, x1, y1], land end first
points = [[180000, 7000], [200000, 7000]]  # m: [x, y]
shelf_break_angle = 0.025              # degrees (default 0.025)
smoothing = 1                          # cells (default 1)
section_file = "output/sections.csv"
point_file = "output/points.csv"
wheeler_file = "output/wheeler.csv"
```

A section is sampled every cell side from its first end to its second, by
bilinear interpolation between the nodes (x, y from the grid origin, as
everywhere). At the end of every step:

- **shoreline**: where the surface, coming from the start of the section,
  last falls below sea level (linear between the samples; none if the
  section is all land or all sea);
- **shelf edge**: the first sample basinward of the shoreline where the
  surface, smoothed by a Gaussian of `smoothing` samples, steepens by
  more than `shelf_break_angle` degrees from one sample to the next.
  Ding et al. take a critical slope of 0.025 degrees; on a shelf with
  deltas this also picks the fronts of the deltas, and a larger angle
  (0.25 degrees, `smoothing = 2`) keeps to the slope break of the
  shelf-slope clinoforms once they have formed;
- **shoreline class** of the step (Helland-Hansen and Hampson 2009, with
  the descending transgressive class of Ding et al.), from the move of
  the shoreline (+ basinward) and the change of sea level: `ARTC`
  ascending regressive (basinward, sea level rising), `DRTC` descending
  regressive (basinward, sea level falling or standing), `TTC`
  transgressive (landward, sea level rising or standing), `DTTC`
  descending transgressive (landward while sea level falls), `STC`
  stationary (a move under `still_move`);
- **shelf-edge class**: `ascending`, `descending` (basinward, the edge
  rising or not), `transgressive` (landward) or `stationary`;
- **dA and dS** at the shoreline of the step before (Ding et al.): the
  accommodation made in the step (sea-level change less uplift) and the
  net sediment of the step (the change of the surface less uplift;
  negative where it eroded). dA - dS is the change of water depth there;
- **stacking class** from dA - dS (Ding et al., Sect. 4.2.2): `R`
  (retrogradation) where it is above 0; below 0, `PA` (progradation to
  aggradation) where it grew since the step before and `APD`
  (aggradation to progradation, with degradation) where it fell;
- **deposit and erosion** along the section (m2): the area of net
  sediment and of erosion in the step, per unit width (Ding et al.'s
  volume per unit width, their sediment flux).

At a point, dA, dS, dA - dS, the stacking class and the water depth at
the end of the step. `sections.csv` has a row per step and section:

```
step,time_ka,section,sea_level_m,shoreline_m,shoreline_move_m,shoreline_class,shelf_edge_m,shelf_edge_z_m,shelf_edge_class,dA_m,dS_m,dA_minus_dS_m,stacking,deposit_m2,erosion_m2
1,100,1,-0.049,150990.9,,,162000.0,-0.790,,,,,,191113.2,206554.9
2,200,1,-0.197,152813.1,1822.2,DRTC,169000.0,-0.707,ascending,-0.1181,-0.0114,-0.1067,,225731.0,206183.2
```

`points.csv` a row per step and point (`step,time_ka,point,x_m,y_m,
water_depth_m,dA_m,dS_m,dA_minus_dS_m,stacking`), and `wheeler.csv` a
row per step, section and sample (`step,time_ka,section,distance_m,
water_depth_m,sediment_m`): the water depth at the end of the step and
the net sediment of the step. A Wheeler diagram is the sediment of each
step coloured by its water depth, with time upwards and the distance
across; `examples/check_examples.py` draws one for example 89 with the
six water-depth windows of Ding et al. (land 10 m and more above sea
level, 0-10 m above it, then 0-10, 10-50, 50-200, 200-500, 500-800 and
more than 800 m of water). Distances and positions are in m from the
first end of the section. Empty fields: no shoreline, no shelf edge, or
no value before it. A section or a point off the grid takes the values of
the nearest edge (the log warns). The files need `sections` (or `points`);
a restart keeps their rows up to the checkpoint, and in an ensemble each
member writes its own.

Example: `89_margin_trajectories_wheeler` (rows above from it); the case
`case_studies/ding2019_margin` measures the five sections of Ding et al.

## 4u. Landform dynamics

`[landformDynamics]` moves sediment over the land and into the sea along a
single drainage network, rebuilt in every sub-step:
- the land surface is filled to the spill level of its closed depressions
  (sea nodes and open edges are the outlets) and every land node drains to
  its steepest neighbour on the filled surface (8 neighbours);
- rivers erode by the stream-power law, solved implicitly down the network
  (Braun and Willett 2013), and carry the eroded load downstream; lakes
  keep what they can hold, reaches flatter than `floodplain_slope` keep a
  share of the load, the rest reaches the sea;
- at the sea the load moves down the sea floor in passes (with the pits of
  the sea floor filled to their spill level), each node keeping part of
  what reaches it, no higher than sea level; then the new deposit spreads
  by diffusion;
- creep (linear diffusion) smooths land and sea floor.

Eroded basement gives the `[sediments]` `base_fractions`; the transported
load keeps its grain mix.

```toml
[landformDynamics]
edge = "extrapolate"             # "extrapolate", "closed" or "fixed"
rain = 2                         # m/a (default 1)
substeps = 10                    # per step (default 1)
routing_depth_limit = 0          # m below sea level where spreading stops (0: none)
fill_initial_depressions = false # fill the start surface's pits first

[landformDynamics.rivers]
erodibility = 2e-7               # m^(1-2m)/a; 0: no river erosion
area_exponent = 0.5              # m, on the discharge
slope_exponent = 1               # n
deposit = true                   # lay down the load in lakes and plains
floodplain_slope = 0.001         # reaches flatter than this keep load
floodplain_share = 0.25          # largest share of the load kept on a reach
lake_fill_limit = 50             # m; most a lake node is filled in a sub-step

[landformDynamics.offshore]
passes = 5                       # passes down the sea floor (0: all laid at the coast)
pass_share = 0.4                 # share of what reaches a node passed on at each pass
spreading_diffusivity = 10000    # m2/ka, diffusion of the new deposit

[landformDynamics.creep]
land_diffusivity = 10            # m2/ka
seafloor_diffusivity = 50        # m2/ka
```

`edge`: `"extrapolate"` continues the slope past the edge and lets water
and sediment leave there; `"closed"` lets nothing leave (the lowest node is
the outlet of the land); `"fixed"` lets everything that reaches the edge
leave. With `"closed"` the load that the sea floor routes to the lowest
node fills the basin up from there, lowest connected nodes first, to sea
level; when the whole basin is full, what is left is laid as a flat fill
above sea level and the log warns (at the first step and in the totals).
Where no sea is left in a closed grid, the rivers' load is laid in the same
way, as a flat fill rising from the lowest node of the land;
`lake_fill_limit` does not apply there, so nothing is lost.
The log gives the volumes eroded, brought to the sea, moved by creep
and lost over the edges.

**Rain.** `rain` falls on the whole land unless a rain period holds:

```toml
[landformDynamics]
rain = 1                         # m/a, outside the periods
rain_per_km = 1                  # m/a more per km of height above sea level (default 0)
rain_exponent = 0.5              # erodibility x (rain in m/a)^0.5 (default 0)

[[landformDynamics.rain_period]] # a wet period
start = 20                       # ka
end = 50                         # ka
rate = 3                         # m/a

[[landformDynamics.rain_period]] # a rain map
start = 60
end = 80
map = "maps/rain.grid"           # m/a (not with rate)
```

- A period holds from `start` up to `end` (ka), taken at the middle of each
  sub-step; where several hold, the last in the file is used.
- `rain_per_km` adds rain linearly with height above sea level (below 0:
  less rain higher up); the rain is never below 0.
- `rain_exponent` e makes the erodibility K P^e (P in m/a): erosion then
  depends on rain through the discharge and through K, as erodibility
  grows with mean rain (Ferrier, Huppert and Perron 2013). With 0 (the
  default) rain acts through the discharge only.

**Orographic rain.** `[landformDynamics.orographic]` adds the rain of a
steady moist wind over the land, by the linear model of Smith and Barstad
(2004, J. Atmos. Sci. 61, 1377-1391), worked out from the surface in
every sub-step. The defaults are the values of their worked example:

```toml
[landformDynamics.orographic]
wind_speed = 15                  # m/s
wind_azimuth = 225               # degrees clockwise from north, the wind comes from there
buoyancy_frequency = 0.005       # 1/s, moist stability of the air
moisture_scale_height = 2500     # m, depth of the moist layer
condensation_time = 1000         # s, cloud water to rain or snow (200-2000)
fallout_time = 1000              # s, rain or snow to the ground (200-2000)
uplift_sensitivity = 0.0083      # kg/m3, condensation per m of ascent
wet_share = 1                    # share of the time this wind blows (0 to 1)
```

- The rain of the wind, in Fourier space,
  P^ = Cw i s h^ / ((1 - i m Hw)(1 + i s tc)(1 + i s tf)), s = U k + V l,
  m the vertical wavenumber of the air flow (their eqs. 12 and 49), is
  computed over the land heights above sea level (the sea counts as 0 m);
  beyond the grid the ground falls smoothly to sea level.
- `uplift_sensitivity` Cw = rho_s Gamma_m / gamma: the saturation vapour
  density at the ground times the moist-adiabatic over the environmental
  lapse rate (their eq. A9); 0.0083 is 7.4 g/m3 x 6.5 / 5.8 (280 K).
- `moisture_scale_height` Hw = -Rv T^2 / (L gamma), about 2500 m at
  280 K (their eq. A4).
- The rain of the wind times `wet_share` is added to `rain` (or the rain
  of a period) and the sum is cut at 0: descent on the lee can dry out
  the background rain too (their eq. 40). Annual rain = wet_share x the
  rain while the wind blows.
- Not with `rain_per_km`. The model holds for stable, near-saturated air
  and a wind that does not change with height (the paper's assumptions).

**Erosion laws.** `law` in `[landformDynamics.rivers]` chooses how the
rivers erode; Qs is the load reaching a node (m3/a), P A the discharge
(m3/a), S the slope to the receiver and Qc = Kc (P A)^a S^b the transport
capacity:

| `law` | erosion | source |
|---|---|---|
| `"detachment"` (default) | E = K (P A)^m S^n, the load plays no part | Howard and Kerby 1983 |
| `"capacity"` | transport-limited: each node takes the height at which it passes on Qc, eroding below and laying down above it | Whipple and Tucker 2002, eq. 4-5 |
| `"linear_decline"` | E = K (P A)^m S^n (1 - Qs/Qc) | Whipple and Tucker 2002, eq. 11 |
| `"parabolic"` | E = K (P A)^m S^n (1 - 4 (Qs/Qc - 1/2)^2) | Whipple and Tucker 2002, eq. 13 |
| `"abrasion"` | E = K (P A)^m S^n Qs/W (1 - Qs/Qc) | Gasparini et al. 2007, eq. 4, 27 |
| `"cover"` | E = K (P A)^m S^n Qs/W exp(-Qs/Qc) | Turowski et al. 2007, eq. 14 |
| `"saltation"` | E = K Qs/W (1 - Qs/Qc) (P A)^-1/4 S^-1/2 | Gasparini et al. 2007, eq. 20 (Sklar and Dietrich 2004) |

```toml
[landformDynamics.rivers]
law = "abrasion"
erodibility = 5e-3               # K; 1/m for "abrasion" and "cover" with m = n = 0
area_exponent = 0                # m (not used by "saltation": -1/4)
slope_exponent = 0               # n, 0 or more (not used by "saltation": -1/2)
capacity_coefficient = 5e-5      # Kc (/a for a = 1.5, b = 1); required by every law but "detachment"
capacity_area_exponent = 1.5     # a (default 1.5)
capacity_slope_exponent = 1      # b (default 1)
width_coefficient = 1            # Kw: channel width W = Kw (P A)^c, m; required by "abrasion", "cover", "saltation"
width_exponent = 0.5             # c (default 0.5)
```

- Every law but `"detachment"` solves the new heights of all land nodes
  together, implicitly (the slope and Qc of the new height), in passes
  down the network until they settle (the largest change of a pass below
  10^-6 m; after 50 passes each height moves half way, which damps
  flip-flops; at most 500 passes). The log counts the sub-steps whose
  heights did not settle; more `substeps` make them settle.
- At or above capacity (Qs >= Qc) the bed is covered: the rock is not cut
  and the excess is laid down. Below it a node first takes up its loose
  deposits, toward the capacity, then cuts the rock, never below its
  receiver. The laws with Qs/W (and `"parabolic"`) do not cut without a
  load: their load comes from upstream, from creep and from loose
  deposits, so channel heads fed only by creep stand high.
- Lakes, pits and fixed edges are handled as for `"detachment"`;
  `floodplain_slope` and `floodplain_share` are not used by the other
  laws.
- `"saltation"` has a peak erosion rate at one slope; where even the peak
  is below the uplift (small drainage areas) no steady state exists
  (Gasparini et al. 2007).

**Rock types.** `[[bedrock_unit]]` `erodibility` (section 4l) multiplies
the rivers' `erodibility` where the unit crops out. Deposits on the rock
erode with `sediment_erodibility` (x `erodibility`, default 1):

```toml
[landformDynamics.rivers]
sediment_erodibility = 1         # x erodibility, on deposits
active_layer = 2                 # m (default 0)
```

- With `"detachment"`, the factor of a node goes linearly from the rock's
  (no deposits) to `sediment_erodibility` (deposits `active_layer` thick
  or more): the rock shows through thin deposits. With `active_layer = 0`
  the deposits are cut with their own factor whatever their thickness.
  Where a sub-step of `"detachment"` cuts through the deposits, they are
  cut first, at the factor of the node, and the rock then at its own factor
  for the time that is left, so a thin veneer from creep does not hide the
  units (example 75: the same channel slopes within 2 % for active layers
  of 0 to 10 m).
- The other laws take up loose deposits before cutting rock, and use the
  rock's factor for the rock.

**Non-linear creep.** `limit_slope` in `[landformDynamics.creep]` makes
the creep flux grow without bound as the slope nears a critical gradient
Sc (Roering, Kirchner and Dietrich 1999, eq. 8):
q = K S / (1 - (S/Sc)^2), K the diffusivity of the node (land or sea
floor).

```toml
[landformDynamics.creep]
land_diffusivity = 3.2           # m2/ka
limit_slope = 1.25               # Sc, gradient (default 0: linear creep)
```

- The ratio (S/Sc)^2 is capped at 0.95, so a slope at or above Sc moves
  20 times as fast as linear creep would; the explicit sub-steps follow
  the derivative of the flux, K (1 + r^2)/(1 - r^2)^2.
- Roering et al. (1999) found K 0.0032 m2/a (3.2 m2/ka) and Sc 1.25 for
  the soil-mantled hillslopes of the Oregon Coast Range.
- Hillslopes then stay below Sc; failure of steeper ground (rock and
  deposits alike) is `[slope_failure]` (section 4e), which runs with
  `[landformDynamics]`.

**Hyperpycnal flows.** Where the river load reaching the sea is dense
enough, the river plunges and its load runs down the sea floor without
settling:

```toml
[landformDynamics.offshore]
plunging_concentration = 1       # kg/m3 (default 0: no plunging)
load_density = 1600              # kg/m3 of the load (default 1600)
bypass_slope = 0.01              # gradient; the load runs on over steeper sea floor (default 0)
```

- The concentration of a sea node that receives river load is
  load x cell area x `load_density` / (discharge x time), in kg/m3.
  From `plunging_concentration` up, all of its load runs down the
  steepest path of the sea floor (8 neighbours, hollows filled), across
  flats, to the first reach gentler than `bypass_slope` after a steeper
  one (the foot of a slope), or to the lowest point, and is spread from
  there (`passes`, `pass_share`). What runs over an open edge leaves the
  grid.
- Each sub-step lays its load in one place, so a long sub-step makes a
  thick pile there, which can also fail (`[slope_failure]`). Raise
  `substeps` until the deposit no longer changes (example 77: 128 parts of
  a 10 ka step).
- Thresholds: 36-43 kg/m3 for a river to plunge into sea water (Mulder
  and Syvitski 1995), about 1 kg/m3 where convective settling of the
  fine load starts the flow (Parsons, Bush and Syvitski 2001).
- The log gives the volume the flows carried down.

Maps per step: `LD_DISCHARGE` (m3/s), `LD_EROSION` and
`LD_DEPOSITION` (m in the step); `LD_RAIN` (m/a, of the last sub-step)
when the rain varies (rain periods, `rain_per_km` or orographic rain).

Examples: `61_upland_river_margin`, `67_orographic_rain_shadow`,
`68_law_detachment_block` to `74_law_saltation_block` (one per law),
`75_law_rock_units_block` (rock units and the active layer),
`76_nonlinear_creep_ridge`, `77_canyon_fed_slope_apron` (hyperpycnal
flows and slope failure) and `case_studies/ding2019_margin`.

## 4v. High-energy events

`[highEnergyEvents]` lays event deposits in the run at given times:
coastal events (tsunamis, storm surges) that carry sand from the shoreface
over the land, and inland floods (`[[highEnergyEvents.flood]]`) routed down
the surface. Without the table nothing changes.

**Coastal events.** At each event time:
1. *Flow over the land.* The water surface stands `shore_flow_depth` above
   sea level at the shore and changes linearly to `runup_height` above sea
   level (default 0) at `inundation_distance` (distance over the land from
   the sea, 8 neighbours, through wet cells only); beyond it the land is
   dry. With a measured run-up height and distance the surface reaches
   the ground at the run-up limit. Flow depth h = surface - ground;
   speed U = `froude_number` sqrt(g h).
2. *Source.* The shoreface (sea cells no deeper than `source_depth`) loses
   `source_thickness` of its top sediment. Here, as everywhere in an
   event, rock of a `[[bedrock_unit]]` of `erodibility` 0 gives nothing:
   the deposits on it can be taken, the rock stays.
3. *Advection and settling* (after Moore et al. 2007). The water over each
   wet cell came from the shore along the shortest path, carrying the load
   at one concentration (load / water volume on the land). Crossing a cell
   over a length ds, grain class i loses the share
   1 - exp(-w_i ds / (U h)) to the bed (w_i the settling velocity of
   Dietrich 1982 or Ferguson and Church 2004); the rest settles on its own
   cell when the flow stops. All the load is laid down: the sheet thins
   landward, coarse classes stay close to the shore.

```toml
[highEnergyEvents]
event_times = [0.5, 1.5]         # ka; or recurrence (ka) and first_event (ka)
shore_flow_depth = 4.85          # m above sea level at the shore (default 5)
froude_number = 0.9              # default 0.9
inundation_distance = 580.0      # m, run-up limit (default 600)
runup_height = 4.85              # m above sea level at the limit (default 0)
source_depth = 30.0              # m, shoreface eroded to this depth (default 10)
source_thickness = 0.012         # m per event (default 0.1)
grain_density = 2650.0           # kg/m3
settling = "dietrich"            # or "ferguson_church"
```

**Inland floods.** Each `[[highEnergyEvents.flood]]` sends `peak_discharge`
in at (x, y) for `duration` hours and routes it down the surface with the
sheet-flow scheme (section 4: depressions filled, 8 neighbours). Each cell
erodes or lays down towards the capacity
`transport_factor` x Q x S x duration / cell area (m; Q discharge, S
slope); fine classes go into the sea as a plume of `plume_length`, filling
it only up to sea level as in sheet flow. A flood takes rock of any
`erodibility` of a bedrock unit. Flow
depth and speed along the path come from Manning's equation in a
rectangular channel of `channel_width`, Q = w h R^(2/3) S^(1/2) / n, the
slope at least 1e-4.

With `transport = "engelund_hansen"` the factor is not given but computed
from the Engelund and Hansen (1967) total load, q_s = 0.05 U^2
(d / (g (s - 1)))^(1/2) theta^(3/2) with theta = h S / ((s - 1) d), at the
Manning depth and speed of `peak_discharge` in the channel, the mean slope
of the steepest descent from the entry and `grain_size` (mm; 0: the median
of the bed at the entry); the log gives the factor. With `keep_slope =
true` an increment of the flood never cuts a cell more than half its drop
to the cells its water goes to, nor lays more than half the rise to its
lowest higher neighbour, and the flood is resolved in up to 200000
increments (otherwise 500). Without it a large factor cuts a pit at the
entry that holds the water, and the volumes eroded then fall as the factor
rises; use it with `engelund_hansen`. Both are off by default.

```toml
[highEnergyEvents]

[[highEnergyEvents.flood]]
times = [0.5]                    # ka; or recurrence and first_event
x = 112.5                        # m, where the flood enters the grid
y = 387.5
peak_discharge = 5340.0          # m3/s
duration = 2.0                   # hours (default 6)
transport_factor = 0.1           # default 0
plume_length = 2000.0            # m (default 2000)
channel_width = 66.0             # m (default 50)
roughness = 0.05                 # Manning n (default 0.04)
transport = "factor"             # or "engelund_hansen" (default "factor")
grain_size = 0.0                 # mm, for engelund_hansen (0: bed median)
keep_slope = false               # default false
```

**Water surface.** `flow_surface = "linear"` (default) is the surface
above. With `"friction"` the surface falls along the flow by the Manning
friction slope Fr^2 g n^2 / h^(1/3) of `land_roughness` (0: fitted so the
flow reaches `inundation_distance`); inundation and run-up are then
results. With `land_erosion = true` the flow takes sand from the land where
it carries less than it can hold in suspension (Smith and McLean 1977
reference concentration).

**Wave solver (experimental).** `flow_surface = "wave"` computes each event
as a train of `wave_count` sine waves (crest first) of `wave_height` (m;
0: fitted at the first event so the flow reaches `inundation_distance`,
then kept) and `wave_period` (s) entering at the seaward end of a profile
along the distance from the sea and running up and back down it (1D
shallow-water equations, HLL fluxes with hydrostatic reconstruction,
implicit Manning friction). The profile is the model's own sea floor down
to `source_depth`; with `shelf_distance` and `shelf_depth` (m seaward of
the shoreline, m deep; for example cut from GEBCO) a measured shelf is
joined beyond it, where it is as deep as the model's seaward edge, in
bins widening from the cell side by 5 % each to 10 m; the wave then
enters at the shelf edge and steepens over the shelf, and the run lasts
the wave train plus its travel time across the shelf. Friction: Manning n
`land_roughness` (default 0.03) on land, `beach_roughness` (0: the same)
on the sea floor and the beach band. The sand is exchanged with the bed
against the capacity of the flow, `wave_capacity`:
- `"suspension"` (default): Smith and McLean (1977), as the sand-sheet
  inversion;
- `"engelund_hansen"`: the Engelund and Hansen (1967) total load;
- `"pickup"`: Takahashi et al. (2000): bed load a (theta - theta_c)^1.5
  (R g d^3)^(1/2) and pickup b (theta - theta_c)^2 (R g d)^(1/2) against
  settling, with a, b and the critical friction velocity of Takahashi et
  al. (2011) for 0.166, 0.267 and 0.394 mm (Sugawara et al. 2014, table 1;
  interpolated in log grain size and held at the end values outside that
  range, an assumption), the suspended load capped at `saturation`
  (default 0.02) and bed load cut by `slope_effect` (default 5) x the bed
  slope along the flow.

The bed shear that moves sand comes from the Manning n of the ground
(as in published tsunami sediment models); `bed_roughness = 0.03` takes
it from a sand bed instead (the drag of plants and buildings slows the
flow but moves no sand). The two bound the real case: plants also shed
turbulence that keeps sand in suspension. Sand comes from the shoreface
and from land within `beach_width` m of the shore; land beyond only
receives sand unless `land_erosion` is set. With `bed_feedback = true`
the bed changes the flow as it is eroded and built up during the event.

```toml
[highEnergyEvents]
event_times = [0.5]
inundation_distance = 420.0
source_depth = 30.0
flow_surface = "wave"
wave_capacity = "pickup"
wave_height = 0.0                # m (0: fitted to inundation_distance)
wave_period = 1200.0             # s (default 1200)
wave_count = 1                   # default 1
land_roughness = 0.05            # Manning n (0: 0.03)
beach_roughness = 0.03           # sea floor and beach band (0: land's)
beach_width = 25.0               # m (default 0)
bed_feedback = true
shelf_distance = [0, 500, 1000]  # m seaward of the shoreline ...
shelf_depth = [8.0, 9.2, 10.7]   # ... and m deep, out to the shelf edge
```

*Tests against the 2004 Indian Ocean tsunami.* The solver was run with
natural settings only: the measured shelf (GEBCO 2020, 15 arc seconds),
the observed range of periods of the 2004 tsunami (1200 to 2400 s; 1200
s fits best everywhere), one wave per event (the examples have one event
per observed wave), saturation 0.02 and slope effect 5 (Sugawara et al.
2014 reference values), sand-bed n 0.03 on the sea floor and the beach,
land n 0.03 to 0.12 (from land use, checked against measured flow depth
where there is one) and a 25 or 50 m beach band (field reports). Only the
wave height is fitted, to the measured inundation; nothing is fitted to
the deposits. Results with the best of these settings (1200 s, land n
0.05, 25 m band; in brackets with `bed_roughness = 0.03`):

- Thailand (Khao Lak, Szczucinski 2012; three groups of transects by
  run-up, below 3 m, 3 to 6 m and above 6 m). Inputs measured:
  inundation and run-up of each group, thickest sheet, distance of the
  10 cm limit, the shelf (GEBCO along 8.75 N). Assumed: a plain of
  uniform slope per group, the same shelf for all groups, the shoreface
  and grain mix of example 62. Result: thickest 8, 15 and 39 cm (6-17,
  6-12, 8-25) against 7, 42 and 52 cm, 10 cm limit none, 542 and 412 m
  against none, 410 and 580 m: two of the three thickest sheets within a
  factor 2, the limits within about a third; as close as the best of a
  scan outside the natural ranges (periods of 300-600 s, 3-5 waves per
  event). Forcing not modelled: in Thailand the 2004 tsunami came in
  trough first (the sea drew back before the first wave), the model's
  wave crest first.
- Kalpakkam (example 66, Srinivasalu et al. 2007). Inputs measured: the
  ground profile, inundation 420 m, run-up 4.2 m, sheet thickness along
  the transect (36, 28, 12, 6 and 2 cm at 50 to 400 m, 54 m3 per m of
  coast), the shelf (GEBCO along 12.53 N). Assumed: shoreface 1:60 to 30
  m (GEBCO does not resolve the first kilometres), grain mix of example
  62. Flow: 2.8 m/s at the shore and 2.3 m/s 100 m inland (no measured
  speed on this transect). Result: 3 m3/m on land (4-5), under 1 cm
  (under 2) at every point: about 15 times too little. Not reproducible
  with these inputs: (1) the digitised ground is 3.4 m high at the
  measured inundation limit against the 4.2 m run-up reported, so a 1D
  flow that stops at 420 m is weaker than the real one; a survey that
  gives both on one profile is needed; (2) the nearshore (0 to 2 km,
  0-30 m deep) is not measured and sets how the wave steepens and how
  much sand it picks up; (3) no wave record at the site (the water level
  or arrival time at the coast, or a nearby tide gauge, would fix the
  height and shape of the wave instead of fitting it); (4) the 1D flow
  cannot concentrate into channels or around the dunes and buildings.
- Ranganathapuram (example 62, Bahlburg and Weiss 2007). Inputs measured:
  inundation 580 m, run-up 4.85 m, flow at least 3.5 m deep, sheet 21,
  12, 10 and 9 cm at 120, 160, 177 and 207 m of coarse and medium sand
  without landward fining. Assumed: the position of the site (not
  confirmed here), so the shelf is the Kalpakkam one; a plain of uniform
  slope 1:120 and a shoreface 1:60. Flow: 3.5, 3.2 and 2.9 m deep and
  2.8-2.5 m/s at 120, 160 and 207 m with land n 0.05; 4.0, 3.6 and 3.3 m
  and 2.5-2.2 m/s with n 0.08 (measured: at least 3.5 m deep; published
  inversions 2.5 to 5 m/s). Result: 2.0, 2.0, 1.6 and 1.3 cm (1.9-3.4,
  even along the transect as measured): 5 to 10 times too little. The
  flow is in the measured range of depth but at the low end of the
  inverted speeds, and at those speeds the pickup holds mostly fine
  sand, while the sheet is coarse and medium. Needed: the site's
  position and shelf, its nearshore bathymetry and ground profile, and a
  wave record (as for Kalpakkam).

A trace of one wave at Ranganathapuram shows where the sand goes: the
inflow carries up to 6 m3 per m of coast over the land, the backwash
takes most of it back and lays it on the shoreface 100 to 1000 m out.
Hindered settling (Richardson and Zaki 1954), leaving the 1 mm class out
of the pickup and a steeper beach face (1:15 to 3 m) did not change the
sheet. A scan outside the natural ranges (periods of 300 and 600 s, 3 to
5 waves per event, saturation 0.04) fits some sites better but describes
a different wave and is a sensitivity test only. Use `"linear"` or
`"friction"` for calibrated results.

*Uncertain inputs: run the wave solver as an ensemble.* In these tests
the misfit comes mostly from inputs that were not measured at the sites:
- where the inputs are measured best (Thailand) the natural settings come
  within a factor 2 of the sheet;
- where the flow was measured (Ranganathapuram) the flow depth is
  reproduced;
- in Thailand the measured sheets lie inside the spread of the natural
  inputs; in India they lie inside it only with waves the 2004 records
  do not show (several short waves of 300-600 s per event), so there an
  input that was not varied (the nearshore, the ground profile, the shape
  of the wave) or the limits below must explain the rest;
- the sheet is the small remainder of a large inflow less the backwash
  (about 6 m3 per m of coast in, under 3 left at Ranganathapuram), so a
  small change of the flow changes it a lot.

One run is therefore not a prediction of a sheet. Fix the inputs that are
measured, give the others their published ranges, run an ensemble
(`--ensemble`, section 7) and compare the measured sheet with the spread
of the members.

| Input | At the test sites | Range to give | Effect in the tests |
|---|---|---|---|
| `wave_period` | no wave record | 1200-2400 s (2004 tsunami) | 1200 to 2400 s: about 3 times less sand (Kalpakkam 3.2 to 1.1 m3/m, Thailand thickest 29 to 11 cm, means over the other inputs) |
| number and shape of the waves (`wave_count`, events) | accounts of several waves (three at Kalpakkam); no record | the observed number of waves | 1 to 5 waves per event (scan without the shelf): Kalpakkam 10 to 53 m3/m, Ranganathapuram 2 to 21 cm, Thailand thickest 18 to 68 cm |
| inundation and run-up (`wave_height = 0` fits the height to them) | measured, at Kalpakkam not on the same profile as the ground | the field values and the ground of the same survey | the ground 3.4 m high at the limit against 4.2 m run-up: weaker flow, about 15 times too little sand |
| shelf and nearshore (`shelf_distance`, `shelf_depth`, shoreface) | GEBCO 2020; 0-2 km (0-30 m deep) not measured, a 1:60 shoreface assumed | a survey or chart of the nearshore; otherwise a range of nearshore depths | the GEBCO shelf added: about 2 times more sand (Kalpakkam 1.4 to 3.2 m3/m at 1200 s, Thailand thickest at most 24 to 49 cm) |
| `land_roughness` | from land use; checked against the flow depth at Ranganathapuram | 0.03-0.12 (land use) | 0.03 to 0.08: Thailand thickest 10 to 26 cm (means), Kalpakkam 1.8 to 2.1 m3/m |
| `bed_roughness` | not measurable | 0 and 0.03 (the two bounds) | 0.03: India 1.2 to 1.7 times more sand, Thailand thickest 8, 15, 39 cm becomes 6-17, 6-12, 8-25 |
| `beach_width` | field reports | 25-50 m | 25 to 50 m: up to 1.3 times more sand with the shelf |
| `saturation` | not measurable | 0.02 (reference value); higher only as a test | 0.02 to 0.04: about 1.5 times more sand |
| grain mix and thickness of the source | assumed (example 62) | samples of the beach and shoreface | not tested |

Two limits are in the code, not in the inputs, and no range of inputs
removes them: the flow is 1D (it cannot concentrate into channels or
around dunes and buildings, or spread sideways), and the wave is a train
of sine waves, crest first (no leading trough, as in Thailand in 2004, and
no short waves riding on the long one). A member that matches the sheet
checks the model only when all its inputs lie in their measured or
published ranges; no single set of inputs fitted the three sites together,
so each site needs its own measured inputs. A site where the measured
sheet lies outside the spread of the members points to a missing input or
to these limits. Example: Kalpakkam with the GEBCO shelf, the period, the
land roughness and the depth of the first shelf point uncertain:

```toml
run = "kalpakkam/run.toml"        # flow_surface = "wave", shelf_* given
output = "kalpakkam/ensemble"
method = "latin_hypercube"         # or "morris" to rank the inputs
members = 40
seed = 66

[[parameter]]
key = "highEnergyEvents.wave_period"
min = 1200
max = 2400

[[parameter]]
key = "highEnergyEvents.land_roughness"
min = 0.03
max = 0.08
scale = "log"

[[parameter]]
key = "highEnergyEvents.shelf_depth[1]"  # m, depth at the shoreline end
min = 4
max = 12

[[measure]]
name = "land_volume_km3"           # sand on the land
kind = "volume"
x = [1800, 2250]

[[measure]]
name = "sheet_50_100m"             # sheet 50-100 m inland, m
kind = "thickness"
x = [1850, 1900]
```

With 6 members (about 3 minutes each, three at a time) the sand on land
ranged from 0.2 to 2.5 m3 per m of coast and the sheet 50-100 m inland
from 0.01 to 0.5 cm, set mostly by the period (rank correlation -1) and
the land roughness (0.7), against 54 m3/m and 28-36 cm measured: the
measured sheet lies outside the spread, so at Kalpakkam the period,
roughness and nearshore depth do not explain the misfit.

Coastal keys and floods can be given together. The event deposits go into
the top layer of the step. Maps per step: `HEE_DEPOSIT` and `HEE_EROSION`
(m, all events of the step), `HEE_FLOW_DEPTH` and `HEE_SPEED` (m, m/s,
largest of the events of the step). The log gives the volumes taken from
the shoreface and laid on land, and for floods the volumes eroded, brought
to the sea and carried over the grid edge.

**Inverse calculations.** `python -m sedarch.highEnergyEvents in.toml
[out.csv]` works outside a run: flow speed (and depth for given Froude
numbers) to move boulders (`[[boulder]]`: Nandasena et al. 2011 sliding,
rolling and lifting, Nott 2003 for comparison, ranges of lift
(after Cox et al. 2020) and friction coefficients (`lift_range`,
`friction_range`), and with `case_table = true` a second file
`<out>_cases.csv` with every threshold for each boulder and case), flow speed from a sand sheet
(`[[sheet]]`: Jaffe and Gelfenbaum 2007) from the largest grain moved
and the reach of the fine grains (`[[advection]]`: Moore et al. 2007),
and the Manning speed of a flood section (`[[channel]]`: from a hydraulic
radius, or the depth from a discharge and width). The
keys are listed at the top of `sedarch/highEnergyEvents/__main__.py`; a
boulder may carry its own `drag` coefficient. Inputs with published values:
`examples/62_tsunami_sand_sheet/inverse.toml` and the field case
`case_studies/eastern_samar_boulders/inverse.toml` (Typhoon Haiyan
boulders, May et al. 2015), `case_studies/chamoli_boulders/inverse.toml`
(Chamoli 2021: a 20 m boulder and a flood section).
`validation/high_energy_benchmarks.py` checks the equations against the
published values. It writes them to `validation/output/`:
- `high_energy_benchmarks.csv`: published and module values of the named
  checks;
- `nandasena2011_appendix_a.csv`: the 244 boulders.

Examples: `62_tsunami_sand_sheet`, `63_outburst_flood_fan`,
`64_storm_washover_reworking`, `65_tsunami_sensitivity_ensemble`,
`66_kalpakkam_tsunami_sheet`. Field case of the coastal event:
`case_studies/sendai_plain` (2011 tsunami, six transects, Abe et al. 2012).

**Preservation.** `python -m sedarch.highEnergyEvents.preservation
run.toml [--mixing 0.02 0.05 0.10] [--erosion 0] [--row N] [--csv out.csv]`
reads a finished run (input and result, both unchanged). It treats the sheet
as kept where it is at least the soil-mixing depth plus the erosion thick
(Szczuciński 2012), and gives for every mixing depth:
- the furthest distance from the sea with such a sheet (m and % of
  `inundation_distance`);
- the % of the sheet area and volume kept.

Distance is measured over the land, as the coastal events measure it. Field
case: `case_studies/thailand_preservation` (2004 tsunami, three run-up groups).


## 4w. Producer communities

`[paleoEnvironment]` grows producer communities (carbonate-producing
associations) at every node. Each community has a population x from 0
to 1 that follows a logistic equation with interactions (generalized
Lotka-Volterra; Bitzer and Salas 2001, eqs. 10-12; Clavera-Gispert et
al. 2017, eqs. 1-3), in ka:

    dx_i/dt = (e_i - death_rate_i + sum_j a_ij x_j
               - mud_harm_i M' - clastic_harm_i C' - sum_k h_ik S_k) x_i
              - b_i x_i^2

- e_i = `growth_rate` x the suitability of the node (0 to 1);
- b_i = `crowding`, or e_i with `carrying_capacity = "full"` (the
  population then levels out at 1 wherever it can grow; with
  `"suitability"`, the default, at e_i / `crowding`);
- a_ij = `rate` of the `[[paleoEnvironment.interaction]]` with
  `producer` i and `by` j (1/ka; + helps, - harms);
- M' = the lime mud made at the node (m/ka), C' = the clastic input of
  the step (m/ka: the rise of the sediment the producers do not make,
  laid down by the processes that ran before);
- S_k = the suspended load of sediment k (kg/m3) and h_ik its
  `suspended_harm` (1/ka per kg/m3: one value for all sediments or one
  per sediment; Gratacós et al. 2009, eq. 4), with the fields of
  section 4x.

The suitability is the minimum (`combine = "minimum"`, the default) or
the product (`"product"`) of trapezoids [A, B, C, D] (0 below A and
above D, 1 from B to C, linear between) of the water depth (`depth`,
required), the slope (`slope`, m/m), the wave energy (`wave_energy`,
with `[[wave]]`) and the clastic input (`clastic_rate`, m/ka)
(Clavera-Gispert et al. 2017, eqs. 4-5), and with the fields of section
4x the light at the bed (`light`, share of the surface light),
`temperature` (degrees C), `salinity`, `nutrients`, the suspended load
(`suspended`, kg/m3), the flow speed (`flow_speed`, m/s) and, with
`[organic]`, the oxygen of the step before (`oxygen`, 0 to 1). `depth = [0, 0, 0, z]` is the
growth that falls linearly from the sea surface to z (Bitzer and Salas
2001, eq. 9).

A community lays down `production` x (m/ka) of its `sediment` and
`mud_production` x of lime mud (`lime_mud_sediment`; required with
lime mud). Above sea level, and where the clastic input is above
`critical_clastic_rate`, the population falls to its `seed` (default
0.001), from which it can grow back; `initial` (default: the seed) is
the population at the start. The deposit never builds above sea level.
Rates in papers per year are per ka x 1000; the harm factors (1/m) stay
as they are.

```toml
[paleoEnvironment]
lime_mud_sediment = 5

[[paleoEnvironment.producer]]
name = "corals"               # letters, digits and _
sediment = 3
growth_rate = 10              # 1/ka
crowding = 10                 # 1/ka
production = 5                # m/ka at a population of 1
mud_production = 0.2          # m/ka
mud_harm = 0.1                # 1/m
depth = [0, 0, 0, 25]         # m

[[paleoEnvironment.interaction]]
producer = "corals"
by = "rudists"
rate = -100                   # 1/ka
```

It runs after the pelagic rain and before slope failure. The equations
are solved per node in sub-steps of an exact logistic step with the
other rates taken at the middle of the sub-step (no population above
0.01 changes by more than 5 %, no more than 0.1 m is laid down per
sub-step). Maps per step, for each producer NAME (upper case):
`PRODUCER_NAME` (population at the end), `SUITABILITY_NAME` and
`PRODUCTION_NAME` (m); `LIME_MUD` (m). The log ends with the volume made
by each community. Benchmarks: `validation/environment_benchmarks.py`
(logistic growth, competition, predator and prey, Bitzer and Salas
2001 experiment 1 and the Mola de Xert column). Example
`78_producer_community_ramp`.

## 4x. Environment fields

With `[paleoEnvironment.water]` the producers of section 4w also see the
water around them. Each step, before the producers grow:

- **Flow.** A steady depth-averaged potential flow (Bitzer and Salas
  2002, eqs. 11-14; Gratacós et al. 2009, eq. 1): div(W grad phi) = -q,
  v = -grad phi, with W the water depth, q the river inflows (m3/s) less
  the `evaporation` (m/a), and phi = 0 on the wet nodes of the
  `open_edges` (west is x = 0, south is y = 0). Water no deeper than
  `min_depth` (default 1 m; Bitzer and Salas 2002, Table 1) takes no
  part. The currents of `[[wave]]` and the tides (peak / sqrt 2) add to
  the speed that settling sees.
- **Transport.** Each carried sediment, and salinity and nutrients,
  follows the steady advection-dispersion equation (Gratacós et al.
  2009, eq. 2): mixing D0 exp(-`mixing_decay` W) (Kaufman et al. 1991)
  plus `dispersivity` x speed; upwind advection; the open edges hold
  the open-sea value (0 for sediment).
- **Settling.** Sediment k settles at f v_s C (kg/m2/s) with v_s its
  `settling_velocity` and f = (v_c - speed)/v_c, 0 to 1, v_c its
  `critical_velocity` (Gratacós et al. 2009, eq. 3; Bitzer and Salas
  2002, eqs. 15-17), and is laid down at `dry_density` within the room
  below sea level (what finds no room is carried on). With
  `carry_lime_mud` the lime mud of the producers goes into suspension
  and settles the same way, in the room they leave.
- **Light.** I/I0 = exp(-(k_w + k_s S) W) with k_w the
  `water_attenuation` and k_s the `sediment_attenuation` (1/m per kg/m3
  of suspended load S). There is no default: give values for the water
  you model.
- **Temperature** from a depth `profile` plus an optional `time_curve`
  (degrees added through time).
- **Salinity and nutrients** as tracers: rivers bring their `salinity`
  and `nutrients`, the open sea `open_sea`; evaporation concentrates
  salt (no evaporite is laid down); nutrients are taken up at
  `uptake_rate` (1/a). Water too shallow to flow, or cut off from the
  flowing water, takes the value of the nearest flowing water.
- **Oxygen** is the `OXYGEN_MAP` of `[organic]` of the step before.

```toml
[paleoEnvironment.water]
open_edges = ["west", "south"]
mixing = 10.09                # m2/a at the surface
mixing_decay = 0.1            # 1/m
dispersivity = 950            # m
evaporation = 0               # m/a
min_depth = 1                 # m
far_field_speed = 0           # m/s of a far-field current through the
                              #   open edges (0: none)
far_field_azimuth = 0         # degrees it goes to (0 = +y, 90 = +x)

[[paleoEnvironment.inflow]]
x = 39750                     # m from the grid origin
y = 13103
discharge = 3.5               # m3/s
sediment_supply = [4.2, 1.8, 1.5, 0, 0, 0]  # kg/s of each sediment
salinity = 0

[paleoEnvironment.suspension]
settling_velocity = [0.026, 0.049, 0.067, 0, 0, 0.03]  # m/day
critical_velocity = [8.25, 20.35, 70.5, 0, 0, 25.25]   # m/day
dry_density = 1590            # kg/m3
carry_lime_mud = true

[paleoEnvironment.light]
water_attenuation = 0.05      # 1/m
sediment_attenuation = 0.1    # 1/m per kg/m3

[paleoEnvironment.temperature]
profile = [[0, 28], [100, 18]]  # [m, degrees C]

[paleoEnvironment.salinity]
open_sea = 35

[paleoEnvironment.nutrients]
open_sea = 1
uptake_rate = 0               # 1/a
```

An inflow goes to the nearest node of water deeper than `min_depth`
that joins the open sea. The flow is solved by conjugate gradients,
the transport by BiCGSTAB preconditioned by a sweep down the flow.
Maps per step: `ENV_FLOW_SPEED` (m/s), `ENV_FLOW_X`, `ENV_FLOW_Y`; with
suspension `ENV_SUSPENDED` (kg/m3, all sediments) and `ENV_SETTLED` (m);
`ENV_LIGHT` (0-1), `ENV_ENERGY` (with `[[wave]]`), `ENV_TEMPERATURE`,
`ENV_SALINITY`, `ENV_NUTRIENTS` and `ENV_OXYGEN` as given. The log adds
the supply, settled and carried-out mass of each sediment, the lime mud
carried and the solver iterations. Benchmarks:
`validation/environment_benchmarks.py` (channel flow, settling against
the exponential, the mass balance of the Bitzer and Salas 2002 bay,
salt under evaporation, the salt profile of an evaporating lagoon).
Example `79_river_fed_carbonate_bay`.

## 4y. Wind-blown sediment

`[[paleoEnvironment.wind]]` tables (one per wind) turn on the aeolian
process, which runs after the producers and fields. Each wind blows for
its `time_share` of every step:

- **Friction velocity** u* = kappa U/ln(z/z0) (kappa 0.40), U the
  `speed` at `wind_height`, z0 = `roughness_factor` x the mean diameter
  of the loose sand / 30 (Kok et al. 2012, eqs. 2.18, 2.21).
- **Thresholds.** Fluid threshold of Shao and Lu (2000), u*ft = 0.111
  sqrt(rho_p g D/rho_a + gamma/(rho_a D)) with `grain_density`,
  `air_density` and `cohesion` (gamma); impact threshold `impact_ratio`
  x u*ft (Bagnold 1941). Raised by `soil_moisture` (gravimetric %) with
  `clay_content` (%) (Fécan et al. 1999) and by roughness elements,
  `roughness_density` lambda with `basal_frontal_ratio`, `drag_ratio`
  and `peak_shear_factor` (Raupach et al. 1993).
- **Flux.** The saturated flux of each class able to move,
  `flux_law` "duran" (Durán et al. 2011, C = 5) or "kawamura"
  (Kawamura 1951, C = 2.78), `flux_coefficient` to change C; shared by
  the classes in proportion to the loose sediment. Every cell carries
  the flux its wind and ground allow, as far as the sand blown in and
  the loose ground let it (the flux saturates over 1-20 m, less than a
  cell). Ground is lifted down to `water_table_height` above sea level,
  at most `erodible_depth` (0: no limit) per wind and step; the
  basement is loose only with `loose_basement`, and then leaves the
  classes the wind does not take on top as a lag. Sand blown into water
  is laid up to the water surface; the rest blows on.
- **Dust.** Classes finer than `dust_diameter` (0.0625 mm) are lifted
  at F = `dust_efficiency` x Q (alpha, 1e-5 to 1e-2 1/m; Kok et al.
  2012, eq. 4.14) and settle downwind as exp(-x/L), L = U 2 eps/w^2
  with eps the `turbulent_exchange` (m2/s; 1 to 1000, Tsoar and Pye
  1987) and w the Stokes settling velocity (`air_viscosity`). Dust
  settles only where no sand saltates.
- **Dunes.** `dunes = "slabs"` replaces the flux routing by the slab
  model of Werner (1995) for grids of metres: slabs `slab_aspect` x the
  cell side thick move `slab_jump` cells along the grid axis nearest the
  wind and stay with probability `deposit_on_sand` or `deposit_on_bare`;
  slabs in the lee shadow (`shadow_angle`) stay (and are not picked
  with `shadow_shelter`); steps above `angle_of_repose` (rounded to
  whole slabs) avalanche; `slab_edges` "periodic" or "open";
  `random_seed`. The number of moves follows from the flux. No dust.
- **Fetch.** `critical_fetch` Fc (m; 0, the default, off) limits the
  supply of a beach: at a fetch F from the water edge, measured along
  the wind over dry ground, the flux is the saturated flux x
  sin(pi/2 F/Fc) for F < Fc (Bauer and Davidson-Arnott 2003, eq. 2a).
  Fc is a few metres in wind tunnels and tens to over 100 m on beaches,
  mainly from moisture (Delgado-Fernandez 2010); Davidson-Arnott and Law
  (1990) measured about 15 m at 5.8 m/s, 30 m at 8.5 m/s and over 40 m
  at 13.9 m/s. With slabs the factor is the probability that a picked
  slab is lifted.

```toml
[[paleoEnvironment.wind]]
speed = 15                    # m/s at wind_height
blows_from = 270              # degrees from north (west wind)
time_share = 0.07             # share of the time it blows
# speed_curve = "curves/wind.toml"   # factor on the speed through time

[paleoEnvironment.aeolian]
flux_law = "kawamura"         # or "duran" (default)
wind_height = 10              # m
air_density = 1.2             # kg/m3
grain_density = 2650          # kg/m3
cohesion = 2.9e-4             # N/m
impact_ratio = 0.8
roughness_factor = 1          # z0 = this x the mean diameter / 30
soil_moisture = 0             # gravimetric %
clay_content = 0              # %
roughness_density = 0         # lambda (with basal_frontal_ratio)
dry_density = 1600            # kg/m3 of the deposit
water_table_height = 0        # m above sea level
erodible_depth = 0            # m per wind and step (0: no limit)
loose_basement = true
dust_diameter = 0.0625        # mm
dust_efficiency = 1e-4        # 1/m
turbulent_exchange = 1        # m2/s
dunes = "flux"                # or "slabs"
critical_fetch = 0            # m from the water edge (0: off)
```

Maps per step: `AEOLIAN_FLUX` (m3 of bulk sand per m width per year),
`AEOLIAN_EROSION` (m lifted, sand and dust), `AEOLIAN_DEPOSITION` (m of
sand laid) and with dust `AEOLIAN_DUST` (m of loess). The log gives the
thresholds of each class, u*, the dust travel length and the drift
potential of each wind (U^2 (U - 12) f, U in knots, Fryberger and Dean
1979) and their resultant, and at the end the sand and dust lifted,
laid and carried off the grid; the budget has an `aeolian` row.
Benchmarks: `validation/aeolian_benchmarks.py` (threshold minimum,
Durán coefficient, flux on a plain along and across the grid, a lag,
dust against exp(-x/L), the Tsoar and Pye travel, drift potential,
slab dunes, fetch from the water edge). Examples
`80_deflation_plain_lake`, `84_beach_fed_dune_field`,
`85_sand_sea_damp_sheets`, `86_outwash_loess_blanket`.

## 4z. Environment classes

`[paleoEnvironment.classes]` gives every node at the end of every step
one environment class (`sedarch/paleoEnvironment/classes.py`), from the
surface, the sea level, the deposit of the step and the maps of the
step:

| Code | Class | Holds when |
|---|---|---|
| 0 | none | land with no deposit in the step |
| 1 | alluvial | land; the deposit of the step is mainly water-laid |
| 2 | aeolian_dune | land; mainly wind-laid sand that can build dunes |
| 3 | sand_sheet | land; wind-laid sand where dunes do not form |
| 4 | loess | land; the wind-laid deposit is mainly dust (Pye 1995) |
| 5 | lake | water not joined to the open sea |
| 6 | lagoon | water joined to the open sea only across reef nodes |
| 7 | shoreface | open water above the fair-weather wave base, mainly clastic deposit (or none) |
| 8 | reef | water; the reef builders' sediment is the largest part of the deposit |
| 9 | inner_ramp | open water above the fair-weather wave base, mainly carbonate deposit |
| 10 | mid_ramp | between the fair-weather and the storm wave base |
| 11 | outer_ramp | below the storm wave base, reached over gentle sea floor |
| 12 | slope | below the fair-weather wave base, sea floor steeper than `slope_angle` |
| 13 | basin | below the storm wave base, beyond a slope |

- **Ramp zones** (Burchette and Wright 1992, Table 1): inner ramp to the
  fair-weather wave base, mid ramp to the storm wave base, outer ramp
  below; a basin lies beyond the slope of a distally steepened ramp.
  A ramp slopes much less than 1 degree, a shelf margin a degree or
  more, hence `slope_angle` 1 degree.
- **Wave bases.** Given depths come first, then wave periods, then a
  setting. A period T gives the effective base, one third of the
  deep-water wavelength g T^2/(2 pi) (Immenhauser 2009, eqs. 4-6). The
  settings are the effective bases of Immenhauser (2009, Table 1):
  `ocean_margin` 30 and 150 m, `epeiric_basin` 8 and 30 m,
  `shallow_clastic_sea` 6 and 15 m, `protected_coast` 1 m (give the
  storm base). Wave size has one mode through time, so the two bases
  are two depths on a continuous probability of waves reaching the bed
  (Peters and Loss 2012).
- **Dunes and sand sheets** (Kocurek and Nielson 1986): wind-laid sand
  is a sand sheet when the mode of its sand is outside 0.1-0.3 mm, when
  it has a peak at 0.3-0.65 mm, when its surface is within the
  thickness of the wind-laid deposit of the water table, or when water
  laid sediment there in the step; else dune.
- **Water** joins the open sea through the four neighbours, starting at
  the wet nodes of `open_edges` (all four by default; with none wet, the
  deepest wet node; `[]`: all water is lake). Ground within 1 mm of sea
  level is water (a platform built up to sea level). Carbonate is the
  sediment of the producers, the lime mud and the `[[growth]]` groups;
  the reef builders are the producers with `builds_reef = true`.

```toml
[paleoEnvironment.classes]
wave_setting = "epeiric_basin"  # or ocean_margin, shallow_clastic_sea,
                                #    protected_coast
# fair_weather_wave_period = 6  # s (instead of the setting)
# storm_wave_period = 10        # s
# fair_weather_wave_base = 8    # m (first)
# storm_wave_base = 30          # m
slope_angle = 1                 # degrees
open_edges = ["west", "south"]  # default all four
```

Map per step: `ENV_CLASS` (code). The class stays with the layer for
`[[facies]]` `environments` (section 4p) and the `ENV_CLASS` curve of
the wells. The log gives the wave bases and at the end the deposit and
share of the node-steps of each class. Benchmarks:
`validation/class_benchmarks.py` (grain-size modes, ramp zones on a
profile, the slope and basin, a sand sheet at the water table, a rimmed
lagoon, lakes). Examples 81-86.


## 4z2. Carbonate platform: light factories and their automaton

`[carbonatePlatform]` grows carbonate factories by light and lets an
occupancy automaton decide which factory grows where. It is off unless
the table is there. A benthic factory grows, at water depth w > 0,

    P(w) = max_rate tanh(I e^(-k w) / I_k)

(m/ka; Bosscher and Schlager 1992, as in eq. 3 of Hidding et al. 2026),
with insolation I, extinction k and saturation I_k, and nothing above sea
level. A pelagic factory grows max_rate times the integral of
tanh(I e^(-k z) / I_k) from the surface to the bed (max_rate per m of
water). The growth of each node is integrated over the step against the
sea level, which moves linearly across the step (fourth-order
Runge-Kutta, sub-steps of at most 0.05 m of growth), and the floor never
grows above sea level. Each factory lays down its own sediment class.

Every node is empty or held by one cellular factory, and a cellular
factory grows only where it holds the node. The automaton is the one of
Burgess (2013) as Hidding et al. (2026, Sect. 2.3) give it. In each move
every node counts, in the 5 x 5 square around it, the other nodes held
by each factory. A held node stays held while the count of its own
factory is within `survive`. An empty node is taken by the first factory
in the order of priority whose count is within `colonise`. All nodes move
at once, and the priority turns by one place each move (round robin).
The start is random, each node empty or held by any factory with equal
chance. By default the automaton evolves by itself: water depth does not
change it. The options after Burgess (2013) and the CarboCAT codes below
tie it to the setting; all are off by default.

```toml
[carbonatePlatform]
insolation = 400              # W/m2 at the sea surface
insolation_curve = [[0, 400]] # [ka, W/m2] (optional; replaces insolation)
cellular_every = 1            # steps between moves of the automaton
random_seed = 1               # of the random start
survive = [4, 10]             # like neighbours for a held node to stay
colonise = [6, 10]            # like neighbours for an empty node to be taken
edges = "mirror"              # beyond the grid: "mirror" (reflected about
                              #   the edge node), "wrap" (periodic)
                              #   or "closed" (empty); or one per axis,
                              #   ["mirror", "wrap"] (x, y), as a strip of
                              #   coast
on_exposure = "nothing"       # nodes at or above sea level (water <= 1 mm
                              #   at the start of the step): "nothing" (the
                              #   automaton ignores the sea), "dormant" (out
                              #   of the move and the counts; the factory
                              #   grows again when the node floods: Burgess
                              #   2013, Sect. 2.5) or "empty" (out, emptied)
exposure_at = "start"         # sea level for the dry nodes and the depths of
                              #   the automaton: "start" of the step, or its
                              #   "end" (after the step's rise, the order of
                              #   CarboCAT: a platform kept up to sea level
                              #   stays wet and in the automaton)
neighbour_depth_limit = 0     # m: a neighbour whose water depth differs by
                              #   d counts 1 - d / limit (1 above 0.9, 0
                              #   beyond the limit); 0: every neighbour 1
production_curve = [[0, 1]]   # [ka, factor] on all production (optional)
occupancy = "automaton"       # or "wave_energy": no automaton, each wet
                              #   node goes to the factory whose
                              #   wave_energy_optimum is nearest its wave
                              #   energy (needs [[wave]])
colonise_by = "priority"      # an empty node goes to the first factory
                              #   that may take it, in a priority that
                              #   turns each move, or "production": to the
                              #   one that makes most at its depth (ties:
                              #   the last; the 2025 CarboCAT)
covered_nodes = "survive"     # a held node on which the downslope or
                              #   cross-platform transport laid sediment
                              #   since the last move keeps the survival
                              #   range, or "recolonise": it must meet the
                              #   colonise range again and may change
                              #   factory (the 2025 CarboCAT, where only a
                              #   node holding its own production alone is
                              #   tested for survival)
settling_half_life = 0        # ka; > 0 turns the active layer on: what
                              #   the factories make and what breaks down
                              #   goes into a loose layer that moves and
                              #   settles with this half-life (0: laid in
                              #   place)
breakdown_rate = 0            # m/ka of the platform's sediment taken back
                              #   from the top of the deposit under water
reworked_above_sea = 0        # m above sea level that swash and tides
                              #   reach: breakdown works there too and the
                              #   active layer's transport sees the water
                              #   this much deeper
transport_solver = "exact"    # active layer: upwind fluxes, then exact
                              #   settling over each sub-step; or "euler" /
                              #   "rk4": the whole rate dC/dt = -div q + S
                              #   - lambda C stepped by forward Euler or
                              #   fourth-order Runge-Kutta (as CarboKitten;
                              #   mass closes, negative values are kept and
                              #   reported, not clipped)
transport_substeps = 0        # 0: as many sub-steps as the Courant limit
                              #   (0.5) and the half-life ask; n: n a step
                              #   whatever they ask (the largest Courant
                              #   number is reported)
loose_in_depth = false        # true: the factories see the water above the
                              #   loose layer, which takes up room, not the
                              #   water above the floor
supply_mixing = 0             # m2/s: mixing that brings carbonate from the
                              #   open sea onto the platform (0: unlimited);
                              #   Great Bahama Bank 104-415 (table below)
supply_yield = 5.4e-5         # m of sediment a metre of open-sea water
                              #   gives before it is used up (table below)
open_sea_depth = 50           # m: water this deep is the open sea
soil_sediment = 5             # class exposed platform sediment becomes
soil_rate = 0                 # m/ka altered on a dry node (0: no soil);
                              #   calcic soils 0.001-0.004 (table below)
soil_depth = 1                # m below the top it reaches (0.5-2)
statistics = false            # facies statistics of the deposition in the
                              #   log and the map CARB_FACIES
statistics_node = [25, 25]    # node (ix, iy, from 0) of the thickness test
                              #   (default: the centre of the grid)
statistics_threshold = 0.001  # m: a step deposits a facies where the
                              #   platform lays more than this
statistics_shuffles = 5000    # shuffled successions of the order test at
                              #   statistics_node (0: no order test)
tidal_range = 0               # m: the statistics class what is laid in
                              #   shallower water as intertidal, above sea
                              #   level as supratidal; 0: the factories
shallowest_production = 0     # m: no growth in shallower water (1 m: the
                              #   intertidal zone); 0: off
onshore_transport = "none"    # "straight" or "refracted": carry a share of
                              #   what each node makes landward (needs
                              #   settling_half_life = 0)
onshore_direction = "north"   # landward: "north" (+y), "south", "east"
                              #   (+x) or "west"
wave_length = 50              # m: waves that bend the "refracted" path
refraction_sensitivity = 5    # F: small bends the path strongly
deposit_depth = [0.5, 0.25]   # m: mean and spread of the water depth under
                              #   which carried sediment is laid
flow_stress = 0               # Pa at the surface of the entraining flow,
flow_stress_depth = 10        #   falling as e^(-w / depth) (m)
downslope_transport = false   # carry a share of what each held node makes
                              #   down the steepest slope (CarboCATLite;
                              #   needs settling_half_life = 0 and no
                              #   onshore_transport)
downslope_keep = 0.5          # share a flow lays where the slope is under
                              #   its transport_gradient
downslope_stop = 0.01         # m: a thinner flow is laid where it is
cross_platform_transport = false  # currents, suspension, bedload and
                              #   gravity flows (Masiero et al. 2020, the
                              #   2025 CarboCAT, Lobyte3D; needs
                              #   settling_half_life = 0, no other
                              #   transport, a grain_size per carried
                              #   factory)
shed_excess = false           # with cross_platform_transport: what the
                              #   factories make beyond the room under
                              #   sea level is carried away in full
current_azimuth = 0           # degrees the current goes to (0 = +y)
current_azimuth_spread = 0    # degrees: normal spread drawn each step
current_depth_limit = 10      # m: no current deeper
current_field = false         # the current is the flow of
                              #   [paleoEnvironment.water] at each node
drag_coefficient = 0.0025     # bed stress rho_w Cd |v| v (with
                              #   current_field)
shields_threshold = 0         # above 0: critical stress theta drho g D
settling_from_grain_size = false  # suspension and settling by the
                              #   settling speed of the grains
suspension_grain_size = 0.00003  # m: finer grains go in suspension
entrain_min_thickness = 0.01  # m: thinner loads are not entrained
suspension_settle = 0.3       # share of a suspended load laid in each
                              #   cell of still water
flow_stop_thickness = 0.1     # m: thinner loads and lobe fronts lay all
# these two are for a whole step: a sub-step takes its share of them. What
# is moved still depends on [time] step_duration
gravity_concentration = 0.07  # sediment concentration Cv of the flows
gravity_concentration_limit = 0.1  # above it: high-concentration speed
gravity_stop_speed = 3.0      # m/s: a slower flow spreads as a lobe
gravity_dispersion = 10       # lobe flow radiation factor
gravity_deposit_share = 0.3   # share each lobe cell lays, growing by
gravity_deposit_growth = 0    #   this each front step
gravity_flow_thickness = 0    # m: above 0 a load goes down as many flows,
                              #   each at most this thick; 0: one flow per
                              #   load and node, as thick as the load
gravity_deposit_porosity = 0.5  # of the beds the flows lay (with
                              #   gravity_flow_thickness)
platform_trajectory = false   # platform top, its largest area and
                              #   centroid each step, and backstepping
platform_top_rate = 0.1       # m/ka: the platform top is the water
                              #   shallower than where the deepest
                              #   factory makes this (2025 CarboCAT)

[[carbonatePlatform.factory]] # one per factory
name = "euphotic"             # letters, digits and _ (map names)
sediment = 1                  # sediment class it lays down
max_rate = 0.5                # m/ka at saturating light
extinction = 0.8              # 1/m
saturation = 60               # W/m2
cellular = true               # grows only where it holds the node
pelagic = false               # grows over the whole water column (max_rate
                              #   is then 1/ka per m of water; not
                              #   cellular unless cellular = true)
profile = "light"             # or "bell": max_rate / (1 + |(w - peak_depth)
peak_depth = 0                #   / width|^(2 sharpness)) at water depth w
width = 10                    #   (m, m, -; replaces the light curve)
sharpness = 2                 #   or "table": max_rate times depth_table
depth_table = [[0, 1], [20, 0.5], [60, 0]]  # [m, factor], depths from 0
                              #   increasing: linear between, flat beyond
                              #   (a measured profile; profile = "table")
production_curve = [[0, 1]]   # [ka, factor] on this factory alone
                              #   (optional; times the platform's curve)
survive = [4, 10]             # this factory's ranges (default: the
colonise = [6, 10]            #   [carbonatePlatform] ones)
reach = 2                     # cells: its square is (2 reach + 1)^2
max_depth = 60                # m, or "light": where its depth factor falls
                              #   to 1e-6 (as the CarboCAT codes); deeper
                              #   it can neither hold nor take a node
neighbour_production = [4, 7, 10]  # production 0 below 4 like neighbours,
                              #   rising linearly to 1 at 7, falling to 0
                              #   above 10 (Burgess 2013)
wave_energy = [0, 50]         # range of the wave energy of [[wave]]
                              #   (WAVE_ERG_MAP) in which it can hold or
                              #   take a node
wave_energy_optimum = 10      # for occupancy = "wave_energy"
transported_sediment = 4      # class it settles as from the active layer
                              #   or is laid as by the onshore or
                              #   downslope transport (default: sediment)
breaks_down_to = "rubble"     # factory whose loose sediment what breaks
                              #   down from this one's deposit joins
                              #   (default: its own)
breaks_down_share = 1         # share of it that goes there; the rest stays
abandon_below = 0             # m/ka: a held node under water whose
                              #   community would make less empties after
                              #   the step (cellular; 0: never); 0.01-0.1
                              #   (table below)
clastic_tolerance = 0         # m/ka of siliciclastic accumulation at which
                              #   it stops making (0: no effect; no measured
                              #   net value, table below)
suspended_sediment_response = [[0, 1], [10, 1], [100, 0]]
                              # water quality: [value, factor] on its
                              #   production from the [paleoEnvironment]
                              #   field, linear between, flat beyond;
                              #   mg/L (ENV_SUSPENDED); also
                              #   temperature_response (degrees C),
                              #   salinity_response, nutrient_response
                              #   (the units given there); the factors
                              #   multiply (default: none)
slope_transport = 0           # m/ka per unit slope: flux -d C grad(floor)
drift_speed = 0               # m/ka: wave drift A e^(-k w) tanh(k w) at
drift_decay = 0.1             #   water depth w, k (1/m), largest at
                              #   k w = 0.72 with 0.30 A
drift_direction = "up_slope"  # towards the shallows, or an azimuth in
                              #   degrees (0 = +y, 90 = +x) it goes to;
                              #   w is the water over the shallower node
                              #   of a face: no drift onto dry land
drift_fields = [[45, 20, 0.1]]  # further wave fields [azimuth (deg), speed
                              #   (m/ka), decay (1/m)]; their drifts add to
                              #   the one above as vectors (optional)
transport_fraction = 0        # share of what it makes the onshore,
                              #   downslope or cross-platform transport
                              #   may carry (0 to 1)
transport_gradient = 0        # m/m: a downslope flow goes on where the
                              #   slope is above it
start_drop = 0                # m: and starts where the drop to the lowest
                              #   neighbour is above it
carry_on_chance = 0           # chance at each try that a downslope flow
                              #   goes on whatever the slope (below 1)
grain_size = 0.0005           # m, with repose_angle (degrees): the
repose_angle = 30             #   entrainment threshold; no grain_size: no
                              #   threshold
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
```

Measured values for the keys that are our own choices (benchmark 55
recomputes each conversion; example 107 runs the supply values):

| Key | Measurement | Value | Source |
|---|---|---|---|
| `supply_yield` | largest CaCO3 loss of Bahama Bank water, 54e-5 mol/l, as mud of 1 g CaCO3 per cm3 | 5.4e-5 (default) | Broecker and Takahashi 1966 |
| `supply_yield` | mean rate 50 mg cm-2 yr-1, half-time 80 days, depth 4.5 m: e = P T / w | 3.5e-5 | same |
| `supply_mixing` | water 150-250 days old 67 km onto a bank 87 km wide: K = x (2W - x) / 2 age | 166-277 m2/s; 104-415 for the ages x 2 or / 2 | same, Fig. 3 |
| `soil_rate` | calcic horizon of stage IV 0.5-1 m (V: 1-2 m) in about 500 ka; mass rate 0.21-0.46 g cm-2 ka-1 | 0.001-0.004 m/ka | Machette 1985 |
| `soil_depth` | thickness of stage IV-V horizons | 0.5-2 m | same |
| `abandon_below` | long-term accumulation of platforms, 10-100 um/yr | 0.01-0.1 m/ka | Schlager 1981 |
| `clastic_tolerance` | sediment over 10 mg cm-2 d-1 harms reefs (37 m/ka at 1 g/cm3) | none: gross trap rates, with resuspension, not net accumulation | Rogers 1990; Fabricius 2005 |
| `suspended_sediment_response` | suspended sediment over 10 mg/L harms corals | 1 up to 10 mg/L; where it reaches 0 is not measured | Rogers 1990 |
| `temperature_response`, `salinity_response` | limits of reef growth: about 18 to 34 degrees C, 23 to 42 psu | 0 at the limits | Kleypas et al. 1999 |

With the measured supply, example 107 lays 1.62 m of mud on the bank in
5 ka (32 mg cm-2 yr-1), against the 1.5 m of soft mud laid since the bank
flooded (30 mg cm-2 yr-1; Broecker and Takahashi 1966); the variants give
1.19-2.13 m. The rates of Machette (1985) are of dust-fed calcrete, not
of alteration in place: soil_rate stays a choice, the range its scale.


The active layer (Hidding et al. 2026, Sect. 2.4–3, after Paola et al.
1992): the loose sediment C of each factory (m) moves with the flux
C (−d ∇η + v(w) n) and settles at the rate ln 2 / half-life; with
breakdown r and no production it tends to r t / ln 2 and the floor then
diffuses with D = d C. Breakdown takes the platform's sediment classes
from the top of the deposit, under water only, into the layer of the
factory that lays that class. The flux is upwinded in conservation form
on the cell faces, in sub-steps that keep the Courant numbers of the
flux and of the floor diffusion below 1/2 and are no longer than the
half-life; it crosses only the edges of an axis that wraps.
`reworked_above_sea` lets breakdown and the transport work up to that
height above sea level (the high-water line of the tides, or the
swash), and the transport sees the water that much deeper, as
CarboKitten's intertidal zone; production is not shifted. A factory's
`breaks_down_to` sends `breaks_down_share` of what breaks down from its
classes to the loose layer of another factory (reef framework to the
rubble it sheds), the rest to its own; mass is kept, and a factory with
`max_rate = 0` and `cellular = false` then holds only what others shed.
After a step's production a held node under water of a factory with
`abandon_below` empties if its community would make less than it
(m/ka): the factory's rate at the mid-step water depth times its
factors at the node (neighbours, clastic input, production curve,
carbonate supply). What it made stays. CarboKitten's automaton feedback
judges what was laid, which the room to grow caps; then a healthy
community on a keep-up top is emptied, and dry nodes too. Ours judges
the community and leaves dry nodes to `on_exposure`, and nodes shallower
than `shallowest_production` too (their zero rate there is the
intertidal rule, not a failing community); it works with any
threshold, in every transport mode, and is counted in the log.

The setting of the platform (CarboCATLite's siliciclastic input,
carbonate concentration and soil, rebuilt). `clastic_tolerance`: the
siliciclastic sediment (every class no factory lays, not the soil and
not a `[cementation]` `to` class whose `from` a factory lays)
that SedArch's own processes laid at a node since the platform's last
step, over the time, is the clastic accumulation rate r; the factory
makes max(0, 1 − r / tolerance) of what it would (Rogers 1990; Woolfe
and Larcombe 1999). The basement is rock and does not count as sediment. The rate, not the thickness of one step, so the
result does not depend on the step. `supply_mixing`: with c the share of
the open-sea carbonate left in the water, each step solves the steady
budget e K ∇·(w ∇c) = P c on the wet nodes (K the mixing, w the water
depth, e `supply_yield`, P what the factories would make, m/ka) with
c = 1 in water deeper than `open_sea_depth`, no flux to dry nodes and at
closed edges; the factories make c of it, so what is made equals what
is mixed in (Broecker and Takahashi 1966; Demicco and Hardie 2002). A
wet area with no open sea gets c = 0. The map CARB_SUPPLY holds c.
Water quality (`suspended_sediment_response`, `temperature_response`,
`salinity_response`, `nutrient_response`): the field [paleoEnvironment]
works out for the step (ENV_SUSPENDED in mg/L, ENV_TEMPERATURE,
ENV_SALINITY, ENV_NUTRIENTS) scales the factory's production by the
factor its table gives at the node, linear between the values and flat
beyond; several tables multiply. A table without its field stops the
run with an error; the log gives the lowest factor reached. Example 111
(our own turbid bay, the bay of example 79).
The default `supply_yield` 5.4e-5 is measured: the largest CaCO3 loss
of Bahama Bank water as mud of 1 g CaCO3 per cm3 (table above; until
C9 it was our figure 1.5e-5, which example 104 keeps). `soil_rate`: on a
node above sea level at the end of the step the platform's sediment
within `soil_depth` of the top is altered to `soil_sediment` at that
rate, from the top down; the basement is rock and is not altered; the
volume stays, so the soil makes no
sediment (CarboCAT's soil routine adds it by diffusing the surface).
The layers already in the result keep the make-up they were laid with;
the map CARB_SOIL holds the thickness altered so far (m).

The onshore transport (`onshore_transport`; Burgess et al. 2001, Basin
Research 13, 1-16; Xi and Burgess 2022, Sedimentology 69, 1769-1788)
replaces the active layer: of what each node makes in a step,
`transport_fraction` is carried where it is entrained (no `grain_size`:
always; else where the slope stress drho g D |grad| plus the flow stress
`flow_stress` e^(-w / `flow_stress_depth`) passes drho g D
sin(`repose_angle`), Warrlich et al. 2002, eq. 20, as Masiero et al.
2020 use it; drho = 1685 kg/m3, calcite less sea water); the rest is
laid in place. A load goes one row landward a move: straight, or across
by tan(theta), theta = [atan(v(i-1) - v(i)) + atan(v(i) - v(i+1))] /
(2 F), with v = sqrt(g L / 2 pi) tanh(2 pi w / L) the speed of waves of
length L at the lateral neighbours (Xi and Burgess, eqs 1-4), so that it
bends towards the shallows. For each load a depth d is drawn (normal,
`deposit_depth`; mean 0.5 m and spread 0.25 m read from Xi and Burgess,
Fig. 1C): it crosses water deeper than d and fills shallower nodes up to
sea level, going on with the rest; when d < 0 (storms) it crosses all
the water and fills the land from the shoreline up to -d above sea
level. The landward edge passes nothing on (the zero-flux edge of
Burgess et al. 2001): what finds no room on its path stays at the node
that made it. Loads leave the nodes from
the seaward row on, and what is laid is the platform's transported
class (`transported_sediment`, default its own). The map
`CARB_CARRIED` (m) is what the step laid by transport, and the log gives
the volume carried by each factory.
`shallowest_production` stops growth in shallower water (1 m in both
papers: the intertidal zone).

The downslope transport (`downslope_transport`) is the steepest-slope
transport of CarboCATLite (the reduced CarboCAT of the Burgess group,
github.com/mindthegap-erc/carbocatlite, Apache-2.0; written anew from
its definitions). It replaces the active layer and the onshore
transport. Of what each held node makes in a step,
`transport_fraction` starts a flow if the node is under water, the flow
is over 1 mm and the drop to its lowest neighbour is above `start_drop`
(m); else it is laid in place. The lowest neighbour is found as
CarboCATLite finds it: of the 8, a lower one is taken, one as high as
the best so far only if it is as near or nearer, so that a neighbour as
high as the node itself never draws the flow. At each try a flow moves
to that neighbour if the slope to it (the drop over the cell side,
diagonals too) is above `transport_gradient` (m/m) or with the chance
`carry_on_chance`; else it lays `downslope_keep` of itself where it is,
raising the floor, and tries again, all of it when under
`downslope_stop`. Where no neighbour is as low it lays all, up to sea
level, then into the neighbours up to sea level, and any rest where it
is. The nodes start their flows in a random order (seeded by
`random_seed` and the step); the flows see the floor with all of the
step's production on it (a load that leaves does not lower it, as in
CarboCATLite) and what the earlier flows laid. CarboCATLite multiplies
the gradient of its parameter file by the cell side in km and uses the
result as both the drop that starts a flow and the slope it goes on:
its 0.3 is `start_drop = 0.03` and `transport_gradient = 0.03` with
100 m cells. The rest of what the node makes is laid in place; the flow
is laid as `transported_sediment`, the map `CARB_CARRIED` (m) is what
it laid in the step, and with `statistics` the carried sediment of each
moving factory is a facies of its own (`carried_<name>`), with the
share of the map of each facies in the log. Our own: a flow never
leaves the grid (an edge that does not wrap has no neighbour beyond it)
and a flow that has made 100 moves per node of the grid lays what is
left (a guard); a flow that ends with no neighbour as high spills into
the 8 neighbours in our order; the depth
dependence of the carried share that CarboCATLite applies with its wave
routine is not taken.

The cross-platform transport (`cross_platform_transport`) follows
Masiero et al. (2020, Computers & Geosciences 138, 104453) as the 2025
CarboCAT (github.com/LivUniQuest/CarboCAT, Apache-2.0; written anew from
its rules) does it, with gravity flows after Lobyte3D (Burgess et al.
2019, Journal of Sedimentary Research 89, 1-12; switched off in the
2025 CarboCAT, where the load sent to them is lost; ours lays it). It
replaces the active
layer and the other transports. Of what each node makes,
`transport_fraction` may be entrained where the load is at least
`entrain_min_thickness`, the node is under water and the shear stress on
the floor beats the critical stress of the grains, 1685 g D
sin(`repose_angle`) (`grain_size` D, m). The stress is the sum of the
current, `flow_stress` tanh(e^(-w / `flow_stress_depth`)) at water depth w
along `current_azimuth` (drawn each step with `current_azimuth_spread`;
none deeper than `current_depth_limit` or on land; the 2025 CarboCAT has
20 Pa, damping 0.001/m, i.e. 1000 m, and 10 m), and the slope, 1685 g D
|grad z| down the slope (Masiero et al. eq. 1.4.2). Grains finer than
`suspension_grain_size` go in suspension cell by cell along the current
(8 sectors); where the current is nil and there is water each cell lays
`suspension_settle` of the load, up to sea level (all once the load is
under `flow_stop_thickness`). Coarser grains go as bedload, cell by cell
along the total stress (with land ahead the path turns to a side, as the
2025 CarboCAT does), until the stress falls under the critical one, the
path comes back on itself or meets land: the load is laid up to sea
level and the rest shared among the 8 neighbours by their water depth.
Where the slope stress beats the current, at the source or on the way,
the load becomes a gravity flow. Gravity flows go one by one, in random
order, down the steepest gradient (rook and bishop distances) of the
energy height z + U^2 / 2g' (U the speed of the last move;
g' = g Cv (2710 - 1025) / 1025 under water, g on land). On a steady
slope S the speed is U = 5 (H / d50)^(1/6) (g H S)^(1/2) above
`gravity_concentration_limit` (Burgess et al. 2019, eq. 7; H the load),
else (8 g Cv H S / (f (1 + a)))^(1/2), f = 0.04, a = 0.43 (eq. 6), with
Cv `gravity_concentration`: U^2 = K S. Over a move of length l to a floor
z_k the new speed follows from the energy height,
z + U0^2 / 2g' = z_k + U^2 / 2g' + (U^2 / K) l, so a flow gains speed on a
slope up to that of eq. 6 or 7 and slows on a flat floor. A flow moves while U > `gravity_stop_speed`,
then spreads as a lobe: each front cell lays `gravity_deposit_share` +
`gravity_deposit_growth` t (t the front step, eq. 9) and passes the rest
to the lower neighbours with neither flow nor deposit in proportion to
(drop / distance)^`gravity_dispersion` (eq. 8); with none lower it fills
to its lowest such neighbour and passes the rest there. Maps of each
step: `CARB_CARRIED` (m laid by the currents) and `CARB_GRAVITY` (m laid
by gravity flows), both as `transported_sediment`; the log gives what was
entrained, laid by gravity flows and carried off the grid. Our choices:
the slope stress points down the slope (the 2025 code takes the gradient
up it); g' is the physical reduced gravity; the speed follows from the
energy height at both ends of a move (Burgess et al. add the run-up at
the near end only, and a flow thicker than about 2.4 m on 100 m cells
then never stops); across an edge that does not wrap a load leaves the
grid and is reported (Masiero et al.: lost); paths are capped at one move per node; the lobe front at 4 (nx + ny) +
10 steps; Table 1 of Burgess et al. (Udepos 3 m/s, Cv 0.07, CvT 0.1,
FRF 10, rdepos 0.3) gives the defaults.

Three options, off by default, put the cross-platform transport on
measured physics. With `current_field = true` the current is the
depth-averaged flow v of `[paleoEnvironment.water]` at each node (its
inflows, its wave-driven currents and its far-field current), with the
bed stress of quadratic drag, rho_w `drag_coefficient` |v| v (0.0025:
Green and McCave 1995), along v at every depth; it replaces
`flow_stress`, `flow_stress_depth`, `current_azimuth`, its spread and
`current_depth_limit`, and the path of a suspended load follows the
current of each cell. A far-field current (`far_field_speed`,
`far_field_azimuth` of `[paleoEnvironment.water]`) holds the open-edge
nodes at the potential of a uniform current, -U (x sin a + y cos a), so
the flow goes round and over what stands in the seaway (a potential
flow: it speeds up over shallow tops, as there is no bed friction in
it). With `shields_threshold` above 0 the critical stress of the grains
is theta drho g D (carbonate sand 0.018-0.027: Prager, Southard and
Vivoni-Gallart 1996) and the slope stress is scaled by
theta / sin(`repose_angle`), so a grain on its repose slope still moves
under no current. With `settling_from_grain_size = true` the grains
settle at w_s = R g D^2 / (18 nu + (0.75 R g D^3)^(1/2)) (Ferguson and
Church 2004, natural grains; R = 1.644, nu = 1.05e-6 m2/s); a load goes
in suspension where the shear velocity (tau / rho_w)^(1/2) beats w_s
(Bagnold 1966), else as bedload, and each cell of water a suspended load
crosses lays 1 - exp(-w_s (1 - u / u_c) L / (W u)) of it, u the current
speed, u_c that of the critical stress, L the distance crossed and W the
water depth (none where u > u_c; all where u = 0 or the load is under
`flow_stop_thickness`); these replace `suspension_grain_size` and
`suspension_settle`.

`gravity_flow_thickness` H (m, with `cross_platform_transport`) sets how
thick a gravity flow is. Without it all the sediment that reaches a node
in a step goes down as one flow as thick as that load, which on a margin
fed by a wide bank can be tens to hundreds of metres, far beyond any real
flow, and changes with the step. With it the load is divided into equal
flows, each at most H thick and carrying at most
H Cv / (1 - `gravity_deposit_porosity`) of sediment as laid; the speed of
eqs 6 and 7 uses the thickness of the flow, not of its load. All flows of
a step go one by one in random order, each over the deposits of those
before it. H can be set from measured beds: 2 m carries a 0.28 m bed at
Cv 0.07 and a porosity of 0.5 (0.28 m is the mean of 463 turbidites at
ODP Site 1003, Great Bahama Bank slope: Bernet, Eberli and Gilli 2000).
Off by default; runs without it do not change.

`shed_excess = true` (with `cross_platform_transport`) keeps what the
factories make beyond the room under sea level instead of dropping it.
A node that reaches sea level, or lies no more than 1e-6 m above it,
goes on making at its rate just under the sea; what does not fit is
handed to the cross-platform transport in full (not only its
`transport_fraction`) and moves off the bank with the currents and
gravity flows. Banks at sea level export much of what they make
(Broecker and Takahashi 1966: the Bahama Bank mud). Mass is kept: the
log gives the volume made beyond the room and shed, per factory. Off by
default; runs without it do not change.

The platform trajectory (`platform_trajectory`) follows Wang, Burgess
and Rankey (2026) and the analysis code of the 2025 CarboCAT. The platform top at the end of each step is where
the water (land included) is shallower than the depth at which the
factory that reaches deepest makes `platform_top_rate` (m/ka; sought
between 1 and 100 m, as theirs; their threshold is 100 m/My). Its
connected areas (8 neighbours) are counted and the area and centroid of
the largest go to `carbonate_platform_top.csv` (time, sea level, number
of areas, km2, centroid x and y in m from the grid origin). The log
gives the backstepping time BsT (km2/My: the fastest loss of the largest
area from one step to the next after the first 20 steps, counted only
if the area stays over 0.1 km2 in the 70 steps after it), the
backstepping distance BsD (the centroids seen from the first one; those
at least one cell from it put by azimuth in bins of 20 degrees; where
one bin holds at least 0.3 of them and no more than 9 bins hold any,
the platform top moved in one direction and BsD is the net move, first
centroid to last, else 1 cell) and the metric BsM = (BsD / nx)
(BsT / grid area), BsD in cells. Our choices: the deepest-reaching
factory is found (theirs: the third); steps without a platform top are
left out of the track, which starts at the first step with one; the
bins sit at multiples of 20 degrees. BsD is our own measure after a
review of theirs: a move below one cell has no resolved direction and
is left out of the bins (in theirs such early jitter alone can fill
more than 9 bins and hide a backstep of 2.6 km), and the distance is
the net move rather than that of the last centroid inside the dominant
bin (which cuts short a path that bends). An arc placed where it holds
most centroids was tried and not taken: it also passes a field of
pinnacles whose largest member wanders over a wide fan. CarboCATLite's margin pick along
one dip line (the curvature of the step's surface where its first
factory dominates) is not taken: the 2025 analysis replaces it.

The default numbers of Hidding et al. (2026) are insolation 400 W/m2 and
three factories: euphotic 0.5 m/ka, k 0.8 1/m; oligophotic 0.4 m/ka,
0.1 1/m; aphotic 0.1 m/ka, 0.005 1/m; all with I_k 60 W/m2.

Maps of each step: `CARB_OCCUPANT` (0 empty, 1, 2, ... the cellular
factories in file order) and `CARB_<NAME>` (m made by each factory; laid
in place without the active layer); with the active layer also
`CARB_ACTIVE_LAYER` (m of loose sediment at the end of the step) and
`CARB_SETTLED` (m settled in the step); with `statistics` also
`CARB_FACIES` (the facies the step deposits: 0 none, 1, 2, ... the
factory that lays the most; with `tidal_range` > 0, nf + 1 intertidal
where the water at the end of the step is shallower than the range and
nf + 2 supratidal where it is above sea level, the peritidal classes of
Xi and Burgess 2022, who take a 1 m tidal range; the statistics and the
order test then use these classes too). The log lists the settings and, at the end,
the volume of each factory, the most growth sub-steps of a step and,
with the active layer, the volume taken back, settled and loose at the
end and the most transport sub-steps.

Facies statistics (`statistics = true`; Burgess 2013, Sect. 2.7), over
every node and step: the spatial entropy of the factory map (Drummond
and Dugan 1999: the share of pairs of edge neighbours in different
states, empty one of them; pairs across an edge only where it wraps) at
the start, its mean over the steps and at the end; the stratigraphic
completeness (the share of
node-steps that deposit); the progradation/aggradation ratio (over each
succession without its hiatuses, a vertical transition to a different
facies over one to the same facies); the transition probabilities of
the facies changes, with the steps of no deposit as a state and without
them; and at `statistics_node` the thicknesses of the facies units (runs
of one facies; a hiatus does not end a unit) against an exponential of
the same mean, F(t) = 1 - exp(-t / mean), with the Kolmogorov-Smirnov
test (D the largest offset, p = Q_KS((sqrt N + 0.12 + 0.11 / sqrt N) D),
Press et al. 1992): p >= 0.10 cannot reject an exponential. What is
counted is the deposition of each step (as CarboCAT), not what the
breakdown leaves of it. The units at `statistics_node` are also tested
for order (Burgess 2016): the Markov metric m of their facies (the
embedded transition-probability matrix T; for each offset j = 1 .. F - 1
the sum of diag(T, j) + diag(T, j - F) over F; m = largest - smallest
sum: 1 for perfect asymmetric cycles, 0.5 for symmetric ones) and the
runs metric r of their thicknesses (each unit counted by its place in a
run of thickening or thinning units; r = (sum I + sum D) / n), each
against `statistics_shuffles` successions shuffled by n swaps of two
units (never two units of one facies together); pm and pr are the shares
of shuffles with m and r at least the observed (under 0.01 very strong
evidence of order, over 0.10 none). Benchmarks:
`validation/carbonate_platform_benchmarks.py` (the production curve, a
column against quadrature, keep-up and drowning under a rising sea, the
pelagic integral, time-step independence, the automaton over 2000 moves,
its rules by hand, and the options: production by like neighbours,
per-factory squares, light depth limits, dry nodes, depth weighting, the
bell profile, occupancy by wave energy; the active layer: its
equilibrium, mass, the effective diffusivity against Table 2 of Hidding
et al. 2026, the drift, edges per axis, no drift onto dry land; the
facies statistics by hand, the Kolmogorov-Smirnov test, the order
metrics of Burgess 2016, Table 1, and the spatial entropy; the onshore
transport by hand, storm deposition, refraction to the shallows, the
entrainment threshold, and the peritidal classes; 35-37 the downslope
flows: to the foot of a steep slope, laid by halves on a gentle reach,
no start under start_drop, a level floor that does not draw a flow, the sea-level cap and spill, mass on a random
floor; 38-42 the cross-platform transport: the current stress law, a
suspended trail in still water, bedload carried off a platform top, the
gravity flow speeds of eqs 6 and 7 by hand, the steady speed and the
stop on a flat floor, a flow down a ramp and its
lobe, mass on a random floor; 43 the platform-top trajectory: the
cutoff depth by hand, connected areas, the backstepping time and
distance of a shrinking platform top, early jitter, a bent path and a
wandering pinnacle; 44 colonise_by, priority against
production; 45 covered_nodes, a covered node judged by the colonise
range; 46 abandon_below, a deep node emptied, one capped at sea level and a
dry one kept; 47
reworked_above_sea, breakdown of stranded deposit with the budget
closed; 48 breaks_down_to, a non-producing factory fed only by
breakdown; 49 clastic_tolerance, production under clastic rain at two
time steps; 50 the carbonate supply against the cosh profile of a
channel, and its budget; 51 soil, alteration from the top down with the
volume kept; 56 water-quality response, production at a uniform
temperature halfway along the table, and the error without the
field; 57 slope failure over a depth, a mud drape that fails alone and
stands with `failure_depth`, and the mean angle of sand on mud; 59
`gravity_flow_thickness`, the number of flows of a load, and the slope on
which a flow 2 m thick starts, by hand). Examples 92,
93 (Model Run 2 of Burgess 2013: dormant dry nodes, light depth limits,
wrapped grid), 94 (the baseline run of CarboKitten with the active
layer), 95 (our own atoll under a westward trade-wind drift) and 96
(Model Run 1 of Burgess 2013 with the facies statistics), 97 (the
Central Luconia platform of Henglai et al. 2024), 98 (islands built
by onshore transport, after Xi and Burgess 2022, Case 5), 99 (the
Luconia platform to seismic), 100 (Model Run 3 of Burgess 2013 with
the downslope transport), 101 (Model run 1 of Masiero et al. 2020,
an isolated platform on a horst, with the cross-platform transport),
102 (our own backstepping isolated platform), 103 (our own reef and
rubble ramp: breakdown to rubble, tidal reworking, abandonment) and 104
(our own mixed shelf lagoon: mud from the coast, the carbonate supply,
soil).

Seismic of the platform (`[carbonatePlatform.seismic]`; the workflow of
Li and AlKawai 2026, EGUsphere 10.5194/egusphere-2026-6612, written
anew from its definitions). The run records, along row `section_row`,
what each factory lays in each step, the net change of the floor and
the water depth, from `start_time` on; at the end:

1. Layers: a step's layer survives as much as no later step erodes
   (the running total of the net change, the youngest first); it keeps
   the factory shares of what was laid in its step (CarboSeis takes
   those of what each factory kept after erosion; ours, a difference
   from it, keeps the step's mix). Below the first
   recorded step lies the basement.
2. Textures: each factory's `textures_shallow`, `textures_mid` and
   `textures_deep`, weighted by the water depth w of the step with
   logistic steps of width `class_width` at `fair_weather_wave_base`
   and `storm_wave_base` (their Table 2). Their fourth facies, the
   oligophotic sediment moved after breakdown, is not kept apart here:
   it settles as its factory.
3. Compaction (Athy 1930): porosity phi0 e^(-c z) of the shares of the
   textures, solid kept, each layer solved from the top down under
   `overburden` m of clastics.
4. Exposure: the time the top of each layer stood above sea level,
   counted from its own step, within `meteoric_zone` m of the surface
   then exposed; m = t / (t + `meteoric_time`).
5. Diagenesis: m x `mouldic_gain` added to the stiff (mouldic) pores,
   m x `cement_loss` taken from the interparticle pores; under
   `burial_cement_depth` the interparticle pores fall by
   e^(-rate (z - depth)); optional dolomite and leaching near the top.
6. Rock physics (Xu and Payne 2009): Voigt-Reuss-Hill minerals, the
   three pore types (aspect ratios `pore_aspect_ratios`) added by the
   differential effective medium with the P and Q of Berryman (1980),
   Q = T_ijij / 5 (the sphere limit checks it), Gassmann brine (or gas
   in `gas_column`).
7. Earth model: `water_depth` m of sea, the clastics (Vp rising by
   `clastic_gradient` per m to `clastic_max_velocity`, Gardner density,
   Castagna Vs) over and beside the platform, the basement under it
   (`basement_thickness` m), Backus averages on `depth_step` m cells,
   traces every `trace_spacing` m.
8. Seismic: level 1, reflectivity in time on `fine_interval` convolved
   with a zero-phase Ricker of `frequency` Hz and sampled at
   `sample_interval`; level 2, point-spread imaging in depth (the
   Ricker band within `max_dip`, tapered linearly from 5 degrees under
   it to 5 over, windows of `psf_window` m half overlapped, each with
   its median velocity; Lecomte
   et al. 2015), then converted to time.

Output beside the result: `carbonate_level1.sgy`,
`carbonate_level2.sgy` (time sections), `carbonate_impedance.sgy`,
`carbonate_velocity.sgy`, `carbonate_porosity.sgy` and
`carbonate_texture.sgy` (depth sections: 1 m written as 1 ms; texture
1-6 the dominant one, 0 outside the carbonate), all SEG-Y rev 1 with
IEEE floats and the trace x in the headers, and `carbonate_zones.csv`.
The zones follow the CarboSeis analysis: interior, the columns whose
top is within 15 m of the platform top; margin, within 300 m of the
interior; slope, the rest over 10 m thick; basin, our choice, the
columns whose top lies within 50 m of the deepest top. For each zone the
log and the file give the columns, the median laid and compacted
thickness, the water depth of deposition, the share laid above the
fair-weather wave base and exposed over `meteoric_time`, the porosity
before and after diagenesis, Vp, density and impedance, the top
reflection coefficient and level-1 amplitude, the level-2 / level-1
ratio, the 90th percentile of the top dip, and the shares of textures
and factories. Benchmarks 29-34 of
`validation/carbonate_platform_benchmarks.py`: the preserved layers, the
compaction (solid kept, layer count independent), the exposure, the
inclusion model (sphere limit, dilute limit, Hashin-Shtrikman bound,
Gassmann), wedge tuning (their Table A1: 30 m against lambda/4 = 37.5
m) and the dip limit of the point spread.

## 4z3. Exchange of sediment with a flow

Sheet flow, stream power, inland floods and the onshore drift of wave fronts
take sediment from the bed and lay it down by the rules
below (`sedarch/core/exchange.py`). Channels do not use them yet. Slope
dispersion and the sediment moved by waves have the same mixing layer and
their own equations (sections 4z4 and 4z5).

Each sediment i has a mobility M_i. A load of L_i (m over the cell) fills
the part R = sum of L_i / M_i of the capacity C of the flow (Hirano 1971;
Parker 1991).

- **Erosion (R < C).** The top of the bed is a mixing layer, `mixing_depth`
  thick and well mixed. Each sediment leaves it in proportion to its share
  times its mobility, and sediment from below keeps the layer at its
  thickness. Mobile grains leave first, so the bed becomes coarser and
  protects what lies below (armouring). After the step the mixing layer is
  laid back as part of the deposit of the step.
- **Thin cover and bare rock.** Only loose sediment is mixed. Cover thinner
  than `mixing_depth` is mixed as a whole. When it is gone, the flow wears
  the basement away as it lies, so only rock that is really removed becomes
  sediment. Rock that contains grains with mobility 0 is not eroded by this
  rule. Limit: a cover of any thickness protects the rock completely until it
  is gone; partly exposed rock is not described.
- **Grains that cannot move** (mobility 0). They stay in the bed and cover
  their share of it, so that the flow takes up less of the other grains: with
  S_i the thickness of sediment i in a thin cover, the flow that goes down a
  path s fills sum of S_i (1 − exp(−M_i s)) / M_i + S_0 s of its capacity,
  S_0 being the thickness of the grains that cannot move. Cover that holds
  any of them is never used up and protects the rock. Such grains in the load
  settle first; the flow may then erode with the capacity that is left.
- **Deposition (R > C).** Each sediment settles in proportion to L_i / M_i
  (Fedele and Paola 2007). The least mobile grains settle first, so a
  deposit becomes finer down the flow.
- **Incision by stream power.** It takes the bed as it lies, without
  sorting, until the load fills the capacity.

```toml
[sediments]
diameters = [0.5, 0.1]
base_fractions = [0.4, 0.6]
mixing_depth = 0.1   # m, default
```

The default of 0.1 m is ASSUMED. Measured values are a few grain sizes for
gravel and the height of the bed forms for sand. Over a step of thousands of
years the bed may be reworked more deeply, but no value is known for that.
A thicker mixing layer sorts the bed more slowly and to a greater depth.

Limit: the equations of a mixing layer can become ill-posed. False
oscillations then appear, and their size depends on the grid. This happens
mostly where a bed erodes into finer sediment, but it can also happen while a
bed builds up and, with three grain classes, while it erodes into coarser
sediment (Chavarrías and others 2018). It does not happen if the mixing layer
is thin enough or thick enough. The exchange inside one cell is not affected;
a flow over many cells may be. Compare runs with another cell size and
another `mixing_depth` before you interpret patterns of grain size that are
only a few cells wide.

References: Hirano (1971); Parker (1991), doi:10.1061/(ASCE)0733-9429(1991)117:2(131);
Fedele and Paola (2007), doi:10.1029/2005JF000409; Chavarrías, Stecca and Blom
(2018), doi:10.1016/j.advwatres.2018.02.011.

## 4z4. Slope dispersion

`[[dispersion]]` is the diffusion of sediment down the slope
(`sedarch/processes/slope_diffusion.py`). It stands for the sum of creep,
wash, storms and small gravity flows over a long time (Flemings and Jordan
1989; Paola and others 1992). Several grain sizes are moved together, and
the mass of each is kept (Rivenæs 1992).

```toml
[sediments]
diameters = [0.5, 0.1]
base_fractions = [0.4, 0.6]
mobility_exponent = 0.3   # default (ASSUMED)
# mobility = [1, 2]       # instead: one value per sediment
mixing_depth = 0.1        # m, default (ASSUMED)

[[dispersion]]
diffusivity = 500         # m2/ka, of a size with mobility 1
level_curve = [[-60, 1], [0, 10], [20, 1]]

[[dispersion]]            # a second group, for the mud only
diffusivity = 200
mobility = [0, 1]
level_curve = [[-200, 1], [-30, 3], [0, 1]]
```

**Flux.** The volume of size i that crosses 1 m of width in 1 ka is

    q_i = K_i · F_i · slope            (m²/ka)

- F_i is the share of size i in the mixing layer, the top `mixing_depth` of
  the bed.
- K_i is the sum over the groups of `diffusivity` × `level_curve` ×
  `time_curve` × `map` × mobility M_i.
- M_i = (1 mm / diameter)^`mobility_exponent`. `diffusivity` is therefore
  that of 1 mm sand. With the default 0.3, a size ten times finer moves twice
  as easily. The default is ASSUMED. Rivenæs (1992) lets mud move 1.5 times
  as easily as sand, and in Eymard and others (2004) the two sediments
  differ 2 to 10 times, but neither gives diameters.

**Unit.** `diffusivity` is in m²/ka (1000 m²/ka = 1 m²/a). The old key
`factor` was described in m²/ka too, but its real diffusivity was 10000 times
larger. Files with `factor` still run: it is read as `diffusivity` = 10000 ×
`factor`, and the log says so.

**Bed.** The surface of a node changes by what comes in less what goes out.
Where it is eroded, sediment of the layers below enters the mixing layer with
their composition. Where it builds up, the deposit has the composition of the
mixing layer (Rivenæs 1992, eqs 6 to 8). Mobile sizes leave first, so a slope
that loses sediment becomes coarser. A node never gives more than it has.
The mixing layer is laid back in the deposit of the step. Nodes where nothing
moves are not mixed.

**Bare rock.** Sediment of any thickness protects the basement until it is
gone; a size that cannot move (K_i = 0) stays and goes on protecting it. Then
the rock is worn as it lies, by what the slope can still carry, in the
fractions of the basement (`base_fractions`, its map, or those of the bedrock
unit). Rock never enters the mixing layer, and only rock that is really
removed becomes sediment. Rock that holds a size that cannot move is not worn.

**Solution.** Finite volumes on the grid nodes, with closed edges. The new
surface is found implicitly, for all nodes at once. The level curve is
averaged over the heights between two nodes, and the composition and the map
are those of the higher one, where the sediment comes from (Eymard and others
2004). The sizes are then moved from the highest node down. This is done
twice per sub-step. Sea level is that of the middle of the sub-step. The
method is stable for any step and makes no new highs or lows; the step is
split so that K_i · dt / dx² stays at or below `[stability]
diffusion_number` (default 1), for accuracy. On a test coast of 8 × 8 km in
20 ka (cells of 100 m, the curve of example 04) the largest error was 0.03 m
at 1, 0.09 m at 4 and 0.005 m at 0.25.

**Limits**
- Diffusion does not describe single events, channels or turbidity currents.
- Unless groups have a `mobility` of their own, all sizes share one level
  curve, and the ratio of their diffusivities is the same at every depth.
- Hard rock has no slower rate of its own: bare rock is worn as fast as loose
  sediment of the same sizes, and the `erodibility` of a bedrock unit does not
  act on dispersion. Eymard and others (2004) add a largest rate of
  erosion; this is not done here.
- It gives smooth slopes. A sharp foreset comes from the level curve, and
  the curve acts only as finely as the cells show it: where it changes within
  5 m of height, cells that span 3 m of height or more are too coarse.
- `diffusivity` is an effective value for the cell size and the time span of
  a run. It is calibrated, not measured.

Tests: `validation/slope_diffusion_benchmarks.py`.

References: Flemings and Jordan (1989), J. Geophys. Res. 94(B4), 3851–3866;
Paola, Heller and Angevine (1992), Basin Res. 4, 73–90; Rivenæs (1992),
doi:10.1111/j.1365-2117.1992.tb00136.x; Eymard, Gallouët, Granjeon, Masson
and Tran (2004), doi:10.1002/nme.974.

## 4z5. Waves

`[[wave]]` brings waves from deep water to the shore and lets them move
sediment. `[wave_fronts]` `transport` chooses one of two rules:

- `"average"` (default): simple and fast; the waves are computed once in a
  model step;
- `"shoreface"`: detailed and slow, for studies of the shoreface itself.

### `transport = "average"`

`sedarch/processes/wave_power.py`

```toml
[[wave]]
sources = [[270, 1.0, 8]]  # from the west, Hs 2 m, period 8 s
factor = 1                 # multiplies the height
sed_factor = 1             # default; 1: the published rates, 0: no sediment

[sediments]
diameters = [0.5, 0.2, 0.05]
roughness = [0.16, 0.0005, 0.000125]  # optional, k_s of each (m)
```

The waves are computed once in a model step, at its middle.

**Power.** Each source of significant height Hs (2 × amplitude × `factor` ×
`time_curve`) and period T enters from deep water and travels across the
grid along the rays of the wave field: the times of arrival, by fast
marching, bend them by refraction. Its power per m of crest is

    F = E c_g,   E = rho g Hrms² / 8,   Hrms = Hs / √2              (1)

with c_g and k from ω² = g k tanh(k h) (h: depth). Along the way

    dF/ds = −D_f − D_b                                              (2)

    D_f = rho f_w u_b³ / 4,   u_b = pi Hrms / (T sinh(k h))         (3)

(friction; Madsen 1994, eq. 9 of Lowe et al. 2005 with the dissipation factor
equal to the friction factor)

    f_w = 0.00251 exp(5.21 r^−0.19) for r > 1.57, 0.3 below,
    r = A / k_s,   A = u_b T / (2 pi)                               (4)

(Swart 1974, as given by Soulsby 1997, eqs. 60a and 60b). Soulsby's eq. 62a,
1.39 (A / z0)^−0.52 with z0 = k_s / 30, was not taken: for the reef flat
measured by Lowe et al. (2005: u_b 0.27 m/s, ω 1.00 1/s, k_w 0.16 m) it gives
f_w = 0.18 against the measured 0.28; Swart gives 0.28. k_s is
the roughness of the median grain of the top `mixing_depth` of the bed: 2.5 ×
its diameter (a flat bed of grains, Soulsby 1997), or its value of
`[sediments]` `roughness` (m, above 0, one per sediment). Use `roughness` for
beds rougher than their grains: for reef framework the measured roughness of
a reef flat is 0.16 m (Lowe et al. 2005). Eq. 2 is integrated through each cell
in Runge-Kutta steps of at most a tenth of F.

Breaking (Thornton and Guza 1983, inner surf zone):

    Hrms ≤ gamma h,   gamma = 0.42                                  (5)

Where the waves would arrive higher, the excess is lost in that cell (D_b).
The first cell of land takes all that is left. The power spent on the bed is
what came in less what left over the grid edges; the log gives both.

**Maps.** `WAVE_ERG_MAP` is D_f + D_b (W/m²) times a reference length of 100 m,
so in W/m, whatever the size of the cells; `WAVE_ERGVX_MAP` and
`WAVE_ERGVY_MAP` are its parts along x and y. `WAVE_HEIGHT` is the local Hs
(√2 Hrms after friction and breaking), the largest of all sources.

**Bed in motion.** The waves carry the composition of the top

    S = max(S_bio, S_surf)                                          (6)

of the bed. S_bio is `[sediments]` `mixing_depth` (default 0.1 m), the depth
mixed by burrowing animals: 9.8 ± 4.5 cm worldwide (Boudreau 1998). S_surf =
1.86 Hb tan β in cells where the waves break, with Hb the local Hs and tan β
the slope of the bed (Ferreira et al. 2000), and 0 where they do not break
(King 1951).

**Transport.** The slope terms of the energetics model of Bailard (1981,
eq. 11) carry each size down the slope of the bed:

    q_i = −K_i F_i grad z                                           (7)

    K_i = rho c_f [eps_B <|u|³> / tan² phi + eps_S² <|u|⁵> / W_i²]
          / ((rho_s − rho) g (1 − p_i))                             (8)

c_f = f_w / 2, eps_B = 0.21, eps_S = 0.025, tan phi = 0.63 (Bailard 1981),
<|u|³> = 4 u_b³ / (3 pi) and <|u|⁵> = 16 u_b⁵ / (15 pi) for the orbital
velocity u_b sin ωt. W_i is the settling speed of the size (Soulsby 1997,
eq. 102); finer grains than 0.0625 mm (the boundary of sand and silt,
Wentworth 1922) settle here as fast as grains of 0.0625 mm, since the slope
term holds only while u_b tan β / W is well below 1, which fails for mud. rho_s = 2650 kg/m³ and p_i the porosity of `[compaction]` at the
surface, or 0.4 without it (a well-sorted sand; Beard and Weyl 1973 give 0.28 to
0.42). F_i is the share of the size in the top S of the cell that the sediment
leaves. K is converted from m²/s to m²/ka. The sources add their K, each times
the `sed_factor` of its group (default 1: the published rates). Between two
cells the harmonic mean of their K is used; on land u_b = 0, so K = 0: the
waves carry nothing on to land and build no bed above the sea.

Eq. 7 is solved implicitly with the scheme of slope dispersion (section 4z4):
the surface at the end of a sub-step, then the sizes cell by cell from high to
low, with S as the mixing layer of each cell, its rock rule and closed grid
edges. A model step is split into sub-steps in which no cell changes by more
than 16 times its S (ASSUMED, for speed): on the former example 09 (until 29
December 2026) the bed is then within 7 % of the mean change of sub-steps of S,
at half the run time. One implicit step per model step is not enough: wet cells
could rise above the sea.

The sub-steps are also limited so that no cell sends out more than 64 times
its S in one sub-step (ASSUMED: a numerical limit, not a property of nature).
The limit is checked again in each sub-step, and the time left is split
further where a cell would send out more. Without it, a bed nearly flat under
a large K (mud in shallow water) passes many times its S through a cell in one
sub-step: the cell is made bare, its rock is worn for all it sends out, the
inflow fills it again, and the surface turns into a checkerboard over tens of
metres of worn rock (example 54, step 2). How far one call with 64 times S is
from one with 16 times S, for 99 % of the cells and at most: 2.1 and 3.5 cm on
a flat muddy bed under 1 m waves; 0.7 to 8.4 and 1.2 to 31 cm in three steps of
example 05; 1.1 to 11.8 and 1.2 to 56 cm in three steps of example 49, where
the bed changes by 5 to 11 m in the step; 0.1 to 0.2 and 0.4 to 0.7 cm in two
steps of example 58. The limit costs time: examples 09, 18, 19, 22, 54, 57 and
58 run 4 to 25 times slower than without it, most where mud lies in shallow
water, and very strong waves can need 10⁵ sub-steps or more in a step. (These
numbers were taken before the test of the laid bed below.)

The bed that a sub-step lays is tested before it is kept. The surface h* is
solved with the shares F_i known at that moment, and the sizes are then laid
with new shares, so the laid bed is not quite h*. Where much sediment passes
through a cell, a small change of its mud share can leave a cell metres above
or below its surroundings. The tests:

1. No cell stands more than S (ASSUMED: S is mixed as one layer, so finer
   detail has no meaning in the model) above, or below, both its own height
   before the sub-step and all its neighbours after it. This follows from the
   implicit equation itself: h* of a cell is a mean, with weights of 0 or more,
   of its height before and of h* of its neighbours, so it cannot lie outside
   them.
2. No cell changes by more than 16 times its S: the limit above, now also held
   by the laid bed.

A sub-step that fails is taken again with half the time; after four good ones
in a row the time is doubled again, up to its first length (half and four:
ASSUMED). Halving must end, since a bed that changes by less than S meets both
tests (step 1 of example 49 needs 16). Should 30 halvings not be enough,
something else is wrong, and the run stops with an error instead of keeping the
bed.

This matters most where a run starts on bare rock. All shares F_i are then 0,
the change foreseen for the step is 0, and the step would be taken in one part:
in step 1 of examples 05, 49 and 58 cells then ended up to 19, 14 and 10 m from
the same step cut into 1600 equal parts. With the test it is 0.3, 1.4 and
0.3 m (for 49 the 1600 parts are themselves not exact: 400 parts differ from
them by 2.1 m). In step 1 of examples 22, 52 and 54 the largest difference from
400 equal parts falls from 3.1, 33 and 7.8 m to 0.1, 1.4 and 0.1 m.

The tests find cells that stand out, not the ordinary error of an implicit step
in time. That error stays. It is largest on steep slopes that fill by metres to
tens of metres in one step: up to about 0.5 m in the later steps looked at in
examples 05, 49, 54 and 58, 0.8 m in example 22, 1.3 m in example 52 (model
steps of 5 ka) and 1.8 m in step 2 of example 19, the same with and without the test. Shorter model steps make it
smaller.

Where a river runs over the bed, a difference of centimetres can send it
another way, and the beds then differ by metres to tens of metres near the
channel. This does not come from the test: without it, and with the limit at 60
in place of 64 times S, examples 52 and 54 end 9.9 and 5.7 m apart (99 % of the
cells) after 12 steps, and example 18, its first surface shaken by up to 1 cm,
53 m apart at its end, because the valley runs elsewhere.

Runs with "average" waves are reproducible: the same file gives the same
bytes. They are not reproducible to centimetres across numerical limits: the
small differences of one call grow over the steps, and whole runs with the
limit at 64 and at 16 times S end 0.3 to 4 m apart (99 % of the cells) on the
examples above. Compare runs made with the same version and settings.

**Limits**
- No onshore push of asymmetric waves (Bailard's <|u|² u> terms) and no
  longshore drift (`[wave_currents]`): the waves only carry sediment down the
  slope, faster where they are stronger.
- K is large: for sand of 0.2 mm under an orbital velocity of 0.5 m/s it is
  about 6e5 m²/ka, and for the finest grains (0.0625 mm) at 1 to 1.5 m/s
  3e8 to 2e9 m²/ka. Silt and clay are spread almost at once over the area the
  waves reach, and a bed without the onshore terms is planed down quickly.
- Friction is that of a flat bed of grains unless `roughness` is given; ripples
  are not known.

Tests: `validation/wave_power_benchmarks.py`.

### `transport = "shoreface"`

The rest of this section is about this rule (`sedarch/processes/wave_fronts.py`,
`sedarch/processes/wave_shoreface.py`, `sedarch/processes/wave_strip.py`).

```toml
[[wave]]
sources = [[270, 1.0, 8]]  # from the west, height 2 m, period 8 s
factor = 0.2               # these waves act 20 % of the time
sed_factor = 1             # 1: as calculated; 0: they move no sediment

[wave_fronts]
transport = "shoreface"
# only to change a default:
breaking = "irregular"     # or "limit", or a number (older files)
# breaker_index = 0.73     # instead of eq. 5a
transport_efficiency = 0.01
max_change = 1             # m
west_edge = "open"         # or "offshore", "side", "pinned", "ghost",
                           # "closed"; also east_edge, south_edge, north_edge
```

**Height and time.** Wave heights are root-mean-square heights H_rms; that
of the deep water is 2 × amplitude. Both breaking papers use this height, and
the energy is ρ g H_rms² / 8. The H in u₀, and so in K_i and S_i of eqs. 7 to
9, is the same H_rms (ASSUMED: Ortiz and Ashton 2016 give one height for
waves of one height). Read as the significant height H_s = √2 H_rms instead,
u₀ would be √2 times larger and K_i (∝ u₀⁵) 2^2.5 ≈ 5.66 times larger; S_i
would not change, but where u₂ is capped at u₀ / 4. `factor` is the share of
the time, 0 to 1. It multiplies the energy and the sediment moved, but not
the height: waves of 4 m during a tenth of the time are not waves of 0.4 m.
Several sources in one group each act for the whole `factor`. The shares of
all sources that act at a time (`factor` > 0, height > 0, `time_curve` > 0)
must add up to 1 at most: otherwise the run stops with an error, for the
waves would act more than all of the time. `time_curve` multiplies the
height.

**Way to the shore.** The length of a wave of angular frequency ω follows
from the depth d,

    ω² = g k tanh(k d)                                              (1)

and gives its speed c and the speed of its energy c_g. The arrival time τ of
the crests over the bed solves

    |grad τ| = 1 / c                                                (2)

(Huygens' principle; Tetzlaff 2005; fast marching of Sethian 1996). Energy
goes at right angles to the crests, along s, so waves bend towards shallow
water, spread behind a gap and meet behind a shoal. A sea floor with a line
of symmetry gives waves with the same line of symmetry. Where crests from two
sides meet, behind a shoal or a wall, the energy runs on along a line one cell
wide; the height on that line depends on the cell size. On the way the waves
lose energy by breaking and by friction:

    div(E c_g s) = −D_b − D_f,    E = ρ g H² / 8                    (3)

**Breaking of irregular waves** (Battjes and Janssen 1978). The depth allows
a largest height H_m. The share Q of the waves that are breaking follows from
how close the height is to it, and they lose energy like a bore:

    H_m = (0.88 / k) tanh(γ k d / 0.88)                             (4)
    (1 − Q) / (−ln Q) = (H / H_m)²,   D_b = (ρ g / 4T) Q H_m²       (5)
    γ = 0.5 + 0.4 tanh(33 s₀)                                       (5a)

s₀ is the steepness of the waves in deep water (Battjes and Stive 1985).
`breaker_index` sets a fixed γ instead. Against the heights measured in six
flume tests (`validation/data/surf_zone_heights.csv`) the error is 2.7 to
5.6 % of the height at the start with eq. 5a, and 1.7 to 9.1 % with γ = 0.73.
The same tests served to find eq. 5a, so this checks the solution and not γ.

**Friction** at the bed, with the speed u₀ = π H / (T sinh kd) next to it and
the friction factor f_w of Swart (1974):

    D_f = (2 / 3π) ρ f_w u₀³                                        (6)

**Sediment.** Waves stir the sediment up, and the water moves faster under
the crest than under the trough, so what is stirred up goes towards the
shore; gravity pulls it back down the slope (Bowen 1980; Bailard 1981; in the
form of Ortiz and Ashton 2016). The speed at the bed has a steady part u₁
(Longuet-Higgins 1953) and a second harmonic u₂:

    u₁ = (1 − Q) 3 u₀² / (4c)
    u₂ = min(3 u₀² / (4c sinh² kd), u₀ / 4)                         (7)

The volume of size i that crosses 1 m of width in a unit of time is

    q_i = K_i (S_i s − grad z),   S_i = (w_i / u₀²)(5 u₁ + 3 u₂)    (8)
    K_i = [16 ε C / (15 π)] u₀⁵ / [w_i² R g (1 − p)]                (9)

z is the bed, w_i the settling speed of the size (Soulsby 1997), R its
density under water over that of water, ε `transport_efficiency` and C = 0.01
the drag coefficient. S_i is the slope at which the size no longer moves.
It is gentler and transport is faster for fine sediment, so coarse sand stays
near the shore and mud goes to deep water. Where the waves are too weak to
move a size (Soulsby and Whitehouse 1997) its K_i is 0. Each cell has the
mixing layer of section 4z3 (`mixing_depth`). Every size keeps its mass, no
thickness becomes negative, and bare rock has exactly no sediment on it. Bare
rock is worn as it lies, only as much as is really removed. A cell is under
water where the sea over it is at least 10⁻⁶ m deep, for the waves and for
the sediment alike. `mobility` and `mobility_exponent` do not act here.

**Grid edges.** `west_edge`, `east_edge`, `south_edge` and `north_edge`
each take a rule for the sediment moved by waves, where the bed lies under
the sea:
- `"open"` (default): `"offshore"`, but `"side"` where the coast crosses
  the edge, that is, where one end of the edge is on land and the other under
  water (ASSUMED). The rule can change as the coast moves; an edge that has a
  strip keeps it.
- `"offshore"`: the sea floor goes on outside the edge in a strip of cells of
  the same size (additional cells outside the domain, LeVeque 2002,
  section 7) that take part in the movement
  (`sedarch/processes/wave_strip.py`). The strip starts at the height of the
  edge cells with copies of their layers and falls seawards with the mean
  slope of the bed at the edge, or is level where the bed does not fall that
  way. It keeps its bed from step to step; what other processes do to an edge
  cell is done to the cells outside it too. It grows as long as waves move
  sediment in its outer half, but to no more than four times the cells the
  grid has that way (all ASSUMED); its outer end is pinned. The edge cell sinks and rises like
  the others. On a shore 16 km long that ends at 40 m depth the mean change
  in 60 000 years is within 0.4 % of that on a grid four times as long; it is
  67 % too large with `"pinned"`, 0 with `"closed"`, and the grid fills with
  `"ghost"`. With other slopes (0.002 to 0.02), depths of the edge (8 to 39 m)
  and waves it is within 2.5 %. If the waves still move the end of the longest strip, the log
  warns: the result then depends on the sea floor assumed outside. This is so
  on a wide shallow shelf.
- `"side"`: also a strip of cells outside, for an edge that the coast crosses.
  It goes on level along the coast, land included, is 8 cells long at first
  and is made twice as long when the changes inside the grid come near its
  end (a row of cells in its outer half more than 0.02 m from the outermost
  on the mean), up to twice the cells that the grid has that way (all
  ASSUMED). A strip offshore of an edge so flat that it would not come to
  water twice as deep grows by the same rule. Its outer end is pinned, and it
  keeps its bed as above. The drift
  comes in over cells that change like those of the grid. No strip is made
  while no wave moves sediment on the edge.
- `"pinned"`: the sediment crosses the edge as it crosses the inner face of
  the edge cell, so the transport has no gradient normal to the edge and the
  edge cell neither gains nor loses by it. What leaves the edge cell inward
  comes in over the edge with the edge cell's composition; what reaches it
  from inside leaves with the composition of the cell it came from. The drift
  along a coast passes such an edge (as the pinned beach at the ends of
  shoreline models, Hanson and Kraus 1989, GENESIS, and Frey et al. 2012,
  GenCade). Offshore, where waves still move the bed, it lets out too much,
  without limit. On an uneven coast with oblique waves the bed after 1000
  years differs by 0.3 to 0.5 m (rms, where it changes by 3 m) from that on a
  wider grid, and by 0.2 to 0.6 m with `"side"`. With waves square to a coast
  with a bulge, or that sinks in the middle, the mean change of the bed is
  within 5 % of that on a grid five times as wide with `"side"`, and 34 to
  48 % too large with `"pinned"`. Where the sides cut the bulge or the basin
  (6 to 7 % of its height left there) it is 14 % too small with `"side"`: the
  grid cannot know the rest, so keep such parts away from the sides. Both
  rules are sources that do not run out: where the middle of the grid sinks,
  they bring in sand. Compare the volumes in the log with what the rivers
  bring.
- `"ghost"`: outside the edge lies a cell like the edge cell, so the bed has
  no gradient across the edge and only the drift K S s crosses it (the
  outflow condition of finite volume methods, LeVeque 2002, section 7.2.1).
  Where drift comes in over a ghost edge, the edge cell fills, and the grid
  behind it.
- `"closed"`: nothing passes. A coast between closed sides turns towards
  the waves at its ends.

The log gives, for each step, the rule of each edge that is not closed, the
cells of its strip and the volume that went out over it (negative: in); the
summary gives the totals, and the volume balance closes with them. A warning
is written when K on an edge with the key `"pinned"` reaches more than 1 % of
the largest K of the map, that of the surf zone (ASSUMED share). No warning
does not mean that little crosses: over thousands of years a much smaller K
still moves much sediment, so look at the volumes in the log.

For the waves themselves an edge is always open. The deep-water flux comes in
over the edge they face most of those that the coast does not cross. Over
another edge they come in by, as much comes in as the node there passes on
across its opposite face, as the waves outside are those of the first edge
(ASSUMED). An edge the coast crosses is such a side edge even if the waves
face it more, for outside it they have broken as they do inside. If the coast
crosses all the edges they come in over, the flux comes in over the one they
face most, of two the one in deeper water (ASSUMED).

A crest reaches the edges at different times. Waves square to an edge start
at its deepest node and the time grows both ways along it. Oblique waves
start at the corner between the two edges they face, and the time grows from
there along both, by the bend of the waves over the depth of each node
(Snell's law, with the speed in the deepest node of these edges as that
outside). Over land the time goes on with the slowness of the last node under
water; if the corner itself is on land, up to the first node under water with
that of the speed outside (ASSUMED).

**Assumptions.** These are not in the papers and are marked ASSUMED in the
code:
- the factor (1 − Q) on u₁ and the cap u₀ / 4 on u₂, as the theory fails in
  very shallow water; the porosity p = 0.4 (whatever `[compaction]` gives);
- w_i in eqs. 8 and 9 is never below that of a 0.0625 mm grain (about
  0.003 m/s). The slope term holds only while u₀ |grad z| / w_i is well below
  1, and for mud it is not. So mud and the finest sand have the same K_i and
  S_i; whether the waves move it at all still depends on its own size;
- sea level limit: waves do not build the bed above the sea. Where a cell is
  full, all that comes in is held back, as a berm at sea level would; eq. 8
  has nothing that stops the onshore drift at the water line;
- shore face: between a cell under water and one on land sediment only moves
  to the sea, and only where the slope is steeper than S_i. Only the part of
  S_i s towards the land counts: where the waves run along the shore or off
  it, the slope alone moves sediment to the sea;
- near the threshold of motion K_i is multiplied by the share of the cell
  that lies above the threshold, so that a cell does not start and stop all
  at once;
- the Shields number is that of a flat bed of grains: roughness 2.5 d
  (Soulsby 1997), as ripples are not known;
- rock without a cover is worn with the K_i of loose grains of its own
  composition; no paper gives how much more slowly waves wear rock;
- Q = 1 only where H is at H_m; where the water deepens again behind a bar
  and H falls below H_m, Q follows eq. 5 (the waves form again). With the
  sharp limit Q is 1 at the limit and 0 below it;
- the H of eqs. 7 to 9 is H_rms (see above);
- the rule "open" of the grid edges, the strips outside open edges (their
  slope, layers and length, and that they follow their edge cells), the edge of
  the deep-water flux and the arrival times over land at an edge, and the 1 %
  share of K above which a pinned edge is called shallow (see above);
- a step of the solver is accepted when every cell is within 0.02 m of its
  solution and no cell under water ends more than 0.02 m above the sea. The
  mass is exact at any difference.

**When the waves are computed again.** The bed changes the waves. They are
computed again as soon as the bed has changed by more than `max_change`
anywhere; a step of the solver in which the bed changed by more is done again
with `max_change` / change of its length but at most half (ASSUMED), one
that does not settle is done again with half, and a step grows by at most
1.5 times after a good one. Each step done again, and each time the mass
balances stop unsettled at their limit of sweeps, is written to the log with
the step and time; the totals are given at the end. Two computations of the waves are at
least 1/10 000 of the (sub-)step apart (ASSUMED). If the bed changes by more
than `max_change` in that time, the log ends with a warning; `[stability]
cap_factor` makes the time shorter. The log gives the number of
computations. The maps `WAVE_ERG_MAP` (energy lost, W/m², times `factor`),
`WAVE_ERGVX_MAP`, `WAVE_ERGVY_MAP` and `WAVE_HEIGHT` (m, the highest of all
sources) are those of the waves over the bed at the end of the waves' turn.

**Run time.** Strong waves all the time (`factor` 1, `sed_factor` near 1) and
mud make the bed change within days. A step of thousands of years can then
need thousands of sub-steps, and a run takes hours. A `factor` that is the
true share of the time, a smaller `sed_factor` or coarser classes make it
faster.

**Accuracy.** Where several sizes are sorted, small differences grow: two
runs that differ in the last digits or in `max_change` can
differ by about 1 m in single cells. On a test map with islands, where the
bed changed by 1.9 m on average (root mean square), `max_change` 1 and 0.02 m
differed by 0.12 m on average. In whole runs the final surface reacts to
small changes as much: in example 07 a start raised or lowered by up to 5 cm
cell by cell changes it by 1.9 m (root mean square, up to 7 m in single
cells). Do not interpret single cells.

**Limits**
- The upper shoreface is too steep. For 0.25 mm sand and waves of 2 m, eq. 8
  gives a slope of 0.048 at 5 m of depth; the usual beach profile of Dean has
  0.009. At 20 m it gives 0.014. Undertow, which carries sand seaward in the
  surf zone, is left out, and the theory of u₂ holds only deeper than about
  10 to 15 m. Do not read the profile of the surf zone as a prediction.
- Bed load is left out. It matters where u₀ is below about 15 w: coarse sand
  and small waves.
- The rise of the water level at the shore by the waves (set-up) is left out.
- Fine sediment is not held at the coast. With 0.1 mm sand a coast 10 m high
  was planed off in 200 ka at `sed_factor` 0.1, so the grain size of a beach
  matters much.
- Cells of 200 m or more on a steep coast hold the whole surf zone in one or
  two cells. The loss per m² is then too low, and the waves are computed many
  times.
- Waves are steady. Reflection, tides, growth by wind and currents that act
  on waves are not included.
- The same waves over thousands of years are an assumption of every run.

Tests: `validation/wave_shoreface_benchmarks.py`,
`validation/wave_front_benchmarks.py`.

References: Bailard (1981), doi:10.1029/JC086iC11p10938; Battjes and Janssen
(1978), doi:10.9753/icce.v16.32; Battjes and Stive (1985),
doi:10.1029/JC090iC05p09159; Bowen (1980), doi:10.4095/102213;
Longuet-Higgins (1953), doi:10.1098/rsta.1953.0006; Miche (1944); Ortiz and
Ashton (2016), doi:10.1002/2015JF003699; Sethian (1996); Soulsby (1997),
doi:10.1680/doms.25844; Soulsby and Whitehouse (1997); Swart (1974); Tetzlaff
(2005).

## 4z5b. Longshore currents and drift

`[wave_currents]` (`sedarch/processes/wave_currents.py`; tests:
`validation/longshore_benchmarks.py`) adds the current that waves drive
along the shore when they break at an angle, and the sand it carries. The
waves are those of `[[wave]]` in the transport of the run; no second wave
model is used.

**Current** (Longuet-Higgins 1970). At the breaker line, with breaking height
H_b, depth h_b = H_b / γ_b, floor slope s and angle θ_b between crests and
contours:

```
v0 = (5 π / 8) (α / C) sqrt(g h_b) s sin θ_b                        (1)
```

Across the shore, X = h / h_b and V = v / v0:

```
V = A X + B1 X^p1    (0 < X < 1),     V = B2 X^p2    (X > 1)        (2)
A = 1 / (1 − 5P/2),  p1,2 = −3/4 ± sqrt(9/16 + 1/P)                 (3)
B1 = (p2 − 1) A / (p1 − p2),   B2 = (p1 − 1) A / (p1 − p2)
```

α = 0.41, C = `drag`, P = `mixing`.

**Drift** (CERC 1984, as given by Mil-Homens 2016, eq. 2.1), solid volume of
sand per second along a shore:

```
Q = k ρ sqrt(g) H_sb^(5/2) sin 2θ_b / (16 sqrt(γ_b) (ρ_s − ρ))      (5)
```

k = `transport_coefficient` (significant height), ρ = 1025, ρ_s = 2650 kg/m³;
the deposit takes 1 / (1 − p) times it, p the porosity of the class (of
`[compaction]` at the surface, else 0.4).

**The waves at the breakers.** The wave model gives the power per metre of
crest F, the direction of the crests and the wave speed at every cell. They
are read where the waves begin to break (the depth limit of `"average"`; a
share of breaking waves of exp(−2) for `"shoreface"`; ASSUMED) and carried
shoreward along the rays; outside, a cell reads its own waves. The height
follows from F by shallow water theory, H_sb = (16 F sqrt(γ_b) / (ρ
g^1.5))^0.4, so both wave models need no other conversion, and the angle at
h_b follows from Snell's law. Note that `"shoreface"` takes 2 × amplitude as
the root mean square height and `"average"` as the significant height: the
same source gives more power, and more drift, with `"shoreface"`.

**Where the sand moves** (all ASSUMED). Contour direction and slope are those
of the bed smoothed with a standard deviation of `bed_smoothing` (default
200 m, ASSUMED: no length that follows from the surf zone was found; the
manual of GenCade, ERDC/CHL TR-12-25, has its smoothing set by calibration).
The smoothing takes 2 (`bed_smoothing` / cell)² passes: none for cells of
about twice this length or more, very many for cells of a few metres. Q is
shared across the shore in proportion to eq. 2: a cell takes the part of the integral of V
(out to X = 4) within the depths h ∓ s d / 2 that it spans (d the cell
width); the cell next to land takes it from X = 0, so a surf zone narrower
than a cell is all in that cell. Elsewhere the upper of the two depths counts
as at least h / 2, and a cell whose upper depth is 4 h_b or more moves
nothing. Without these two bounds a hole in the bed, with steep sides, takes
a full share of the surf zone and is dug ever deeper. Drift aimed at land or
a closed edge turns along the other grid direction, or stops.

**The bed.** Only sand (0.0625 to 2 mm) moves. A cell sends the sand share of
its mixing layer (`mixing_depth`), and takes up what comes in in the same sub-
step, cell after cell along the current. Gravel and mud stay, and rock that
holds either is not worn. The balance of each sediment is checked (eq. 6).

**Edges.** All edges are open with `"average"`; with `"shoreface"` a
`"closed"` edge of `[wave_fronts]` lets nothing in or out (its other rules
act on the sediment of the waves only). Over an open edge sand leaves as the
drift takes it. What comes in is said for each edge by `west_inflow`,
`east_inflow`, `south_inflow` and `north_inflow`:

| value | what comes in |
|---|---|
| `"none"` (default) | nothing: sand can only leave |
| `[0, 0.02, 0]` | a supply: m³/s of each sediment, pores included, long-term mean, as in the `sources` of a river. Sand only (0 for the others). `<edge>_inflow_curve` (by time, ka) multiplies it |
| `"continues"` | what a shore like that of the edge cells sends: sand of their mixing layer and, where that is not full, of the sand rock under it |

A supply enters whole, shared among the cells of the edge in proportion to
the drift that would come in there (or, where the drift runs out all along the
edge, to that; ASSUMED). What the drift cannot carry on stays at the edge.
Where the drift moves nothing at the edge nothing enters, and the log warns.
What came in stands under "in" in the balance of the run, and for each edge in
the log. With `[provenance]` the supply is a source of its own, `edge_inflow`.

With `"none"` the shore is worn back from the edge the drift comes from. The
wear reaches about sqrt(D t) into the grid (D the diffusivity of the shore;
Pelnard-Considère 1956), so in a short run a wide grid keeps it away from the
part that matters; a long run needs a supply. In the first cells at the edge
(the length of the smoothing, `bed_smoothing`) the bed is worn too deep.
`"continues"` has no limit: once a little sand lies in the edge cells more comes in, and the
sum can be far above what the sources give. It is meant for short runs of a
uniform shore.

**Time.** Each source of waves drives the drift for the time it acts: all of
a step with `"average"`, its share `factor` with `"shoreface"`; `sed_factor`
of `[[wave]]` does not apply. The waves are computed once a step with
`"average"`, and again after the bed has changed by `max_change` with
`"shoreface"`.

**Drift between cells and sub-steps** (numerical). Near the shore the drift
grows with depth, so that unevenness of the bed runs against it. The drift is
therefore taken at the faces between the cells with the flux of Godunov (1959;
LeVeque 2002, section 12.5), from the depths on both sides. The bed is solved
implicitly (linearly implicit Euler, Hairer and Wanner 1996, section IV.7), the
share of sand in each cell and sand that goes round between cells included.
Neither evening out of the shore nor bed forms limit the sub-step, and a
uniform beach stays uniform away from its edges. For accuracy no cell changes
by more than 5 % of its depth (at least 1 m; ASSUMED) in a sub-step. Every flux
leaves one cell and enters the next, so sand is kept whatever the error of the
solution. Bends of the shore still grow under waves that break at more than 45°
(Ashton and Murray 2006); sub-steps follow that growth up to 1000 a step
(ASSUMED), so in steps much longer than the time of growth such bends grow too
slowly. A step that would need more than 2 million sub-steps stops the run with
an error.

**Limits.** The breaking waves of `"average"` are those over the bed at the
start of the step, however much the drift then changes it: take short steps,
or `"shoreface"`. The deposit depends strongly on `bed_smoothing`. The
current map is the time-weighted current over the bed at the start of the
step. The wave set-up, which would lower the slope and the current by some
12 % (Longuet-Higgins 1970, part 1, appendix 1), is not applied.

References: Ashton and Murray (2006), J. Geophys. Res. 111, F04011; CERC (1984)
Shore Protection Manual; Godunov (1959), Mat. Sbornik 47, 271–306; Hairer and
Wanner (1996), Solving Ordinary Differential Equations II; LeVeque (2002),
Finite Volume Methods for Hyperbolic Problems; Longuet-Higgins (1970),
J. Geophys. Res. 75, 6778–6789 and 6790–6801; McCowan (1894); Mil-Homens
(2016), thesis, TU Delft; Pelnard-Considère (1956), 4èmes Journées de
l'Hydraulique, 289–298; Wentworth (1922).

## 4z6. Rivers, lakes and deltas

A `[[channel]]` group without `event_period` and `event_duration` is a river
(`sedarch/processes/rivers.py`, `lakes.py`, `bends.py`; tests:
`validation/river_benchmarks.py`). A group with them is a turbidity current
(section 4z7).

**All the supply enters the model.** The sediment of a source row (m³/s of
each sediment, pores included) is the volume laid down, as a long-term mean
rate over the whole time, whatever the step length. What leaves over the
grid edges is written in the log at the end of the run, and so is what the
river took from the basement where it cut through all the layers (that
joins the load: laid + lost = supply + basement taken).

**Run files written before 22 Dec 2026.** The old river code added each
sediment rate × 3.1e6 s to the river every step, whatever the step length,
so the numbers of those files are one step's volume / 3.1e6 s. Convert them
to mean rates as value × 3.1e6 / (step_duration in s), with 1 ka = 1000 ×
365.25 × 86400 s (about 1e5 times smaller for steps of 10 ka). The examples
and case studies were converted on 22 Dec 2026 (a comment above `sources`
says so).

**Size of the river.** For a load of mean diameter d (of its sand and
gravel, at least 0.15 mm) and the water of the source in flood Q:

- sand (d < 2 mm): width, resistance and load in flood of the fit to 60
  measured sand-bed rivers (Wilkerson and Parker 2011, eqs. 21a, 40 and 42),
  with the transport law of Engelund and Hansen (1967);
- gravel (d of 2 mm or more): Parker et al. (2007, eqs. 10a, 35, 36, 37) with
  the transport law of Parker (1978). They use the median diameter of the
  bed surface; the model uses the mean of the load, an approximation.

Width follows from the water and d. Depth and slope (used for the sub-steps,
hollows, changes of course and bends) are those of the load in flood of
eq. 42 (gravel: eq. 37), of the water and d alone, or of the supply in flood
(below) where that is larger. Outside
the measured rivers (sand: 12 to 21 600 m³/s, 0.094 to 0.5 mm; gravel: 2.7 to
5440 m³/s, 27 to 167.5 mm) the log says the law is an extension.

**Flood share.** Rivers do their work in floods. I is the load of sand and
gravel of the mean year over the load the river would carry with the flood
flow of `sources` all year. It is **not** the share of days above bankfull:
lower water carries sediment too, so I is larger than that share (a river
with a mean flow of 16 000 m³/s that is above 30 000 m³/s on 13 per cent of
the days has an I of 0.4 to 0.6, with a load that goes as the flow to the
power 1.5 to 2.5). From a flow record: the mean of (Q / Q_flood)^n over all
days. It is set by the water, not by the sediment: `flood_share`, or else
0.1, the median flood intermittency of 201 gauged rivers (Hayden, Lamb and
McElroy 2021, doi:10.1029/2021GL092598). Their 5 to 95 per cent range is
0.0064 to 0.73 (sand beds: median 0.16, gravel beds: 0.092, not told apart
within their uncertainty), so give `flood_share` where the river is known.

The load in flood that enters is the supply of sand and gravel / I. The river
carries what its slope allows: fed less, it takes up its bed (with no supply
it only erodes); fed more, it raises and steepens its bed. All of the supply
enters in either case. Where supply / I is above the load of eq. 42 (gravel:
eq. 37) the log says so once per source.

**Bed.** Along its course the river raises or lowers its bed until it can
carry its load (eq. 5 of Paola et al. 1992, solved implicitly). Where it lays
sediment, each size takes a share in proportion to its settling speed times
its share of the load; where it erodes, it takes what the layers hold. Mud
(finer than 0.062 mm) is not part of the bed load; on land `mud_with_sand`
parts of mud are laid with each part of sand and gravel, as long as there is
mud (Parker et al. 2008).

**Sea and lakes.** At the mouth the load spreads in the water. After the
water has crossed an area A, the share of a size still carried is
exp(−w A/Q), w its settling speed (Soulsby 1997); cells take it in the order
of their distance from the mouth, and nothing is laid above the water level.
A lake is a hollow deeper than the river; its level is that of its lowest
outlet (priority flood, Barnes et al. 2014), and what it does not keep goes
on from the outlet. Shallower hollows are crossed. Hollows that drain into each
other, or back to the river itself, count as one, filled up to the lowest way
out of all of them; where that way leaves the river's own course, the loop
behind it is cut off. The ground of the loop stays as it is.

The log gives the number of jumps of the course: the parts of a step in which it
left more than 5 river widths (5 cells, on wider cells) of its old length by
more than 5 widths. It says how many came after a change of course (below) and
how many round a mouth bar; the others have another cause, such as a lake, or
ground changed by the other processes. A course that only goes on beyond its old
end, or ends sooner in the sea, is no jump.

**Course and change of course.** The river takes the steepest way down from
the source. The way down may have any direction: at each cell it is that of
the steepest of the eight triangles between the cell, a neighbour across a
side and one across a corner (Tarboton 1997, doi:10.1029/96WR03137). The
course goes to the one of the two neighbours that keeps it nearer to this way
over its whole length (method D8-LTD, Orlandini et al. 2003,
doi:10.1029/2002WR001639), so a river does not turn to the lines of the grid. It
keeps its course until the bed of a cell on it has risen by
`avulsion_depths` channel depths (Mohrig et al. 2000); then it takes the
steepest way again. Below a lake it also takes it again from where the kept
course would meet its new course above the lake: the river passes no cell
twice. The course never leaves the grid over the edge beside
its source (two cells or fewer away, ASSUMED). A step of the run is split so
that no cell rises by more than one depth in a part, and one part lays down
no more than 4 H Δ² max(1, B/Δ) (Δ the cell side, B the width). Several
sources are taken in turn, in an order that changes from step to step.

**Mouth.** A bar grows in front of a river mouth until the water over it is
less than 0.4 of the depth of the channel; then the flow goes round it and the
channel forks (Edmonds and Slingerland 2007). Each time the mouth has moved on
by `mouth_bar_widths` channel widths (one cell at least, ASSUMED), the river
leaves its course at the fork, the last land cell when the course was taken,
and takes the steepest way from there. The default, 10, is the mean of 10
river-dominated deltas (Wright et al. 1974, as given by Fagherazzi et al.
2015); simulations gave 3.5 to 12. Only the way the river has built itself
counts, not a mouth moved by the sea level, waves or tides. The arms carry the
water in turn and start at the same fork (ASSUMED).

**Bends.** With `bank_migration` above 0 the centre line of the course moves
by the bend law of Howard and Knutson (1984) in the form of Ikeda, Parker and
Sawai (1981): the bank moves at k B (B C) minus 2.5 times the same weighted
over the river upstream (weight exp(−2 C_f ξ / H)), C the curvature; the
rate falls as the sinuosity^−2/3 and the depth grows as its 1/3 power. A loop
that comes back to within one width of itself is cut off. The first 20
widths of the course are held straight and the rate grows to its value over
the next 20. The line is kept from step to step. At a change of course the river
keeps the course and the line down to the cell that rose, and takes the
steepest way from there.

**What slows the bends.** The outer bank lies half a width from the centre
line. From there the ground is looked at over the distance the river can move
in the time, and each piece of it costs its length over its speed (Limaye and
Lamb 2013, eqs. 5 and 6). The speed is that of the bend law times

* `old_bank_speed` in ground the river has not yet worked over, over its full
  width. No value is given here: the share needs a measurement. A value below
  1 also makes the mean speed of the bends smaller than `bank_migration`
  alone would;
* with `bank_height = true` (the default), the depth of the river over the
  height of the bank above the bottom of the river, where that is below 1
  (Limaye and Lamb 2013, eq. 12, after Lancaster 1998 and Parker et al. 2011):
  1 for a bank level with the bed of the model (which stands for the top of
  the river's own deposits), 1/2 for one a depth higher, 1/4 for one three
  depths higher. It slows a river and never stops it;
* with `bank_height = true`, 1 − f, f the share of the bank between the bottom
  of the river and one depth above it that is rock of `erodibility` 0 (their
  eq. 4b). For other rock no speed of a bank is known, and it slows nothing;
* with `mud_bank_speed` = r, r^((f − f_r)/(1 − f_r)), f the share of mud in
  the height of the bank (pores included) from the bottom of the river to the
  top of the bank, read from the layers. f_r is the share in the belt the
  river lays itself (from `mud_with_sand`; 1/2 with equal pores and the
  default), since `bank_migration` is measured on rivers in their own belts:
  1 in the belt, r in mud alone, a straight line in the logarithm between, as
  measured on the lower Mississippi by Wu et al. (2025,
  doi:10.1126/sciadv.adv7637, Fig. 7A). In ground with less mud than the belt
  the speed is 1 (ASSUMED). So a river leaves its belt slowly where the plain is
  mud, and an old belt under mud counts for what it is. r has no default. It
  needs a measurement, and one must say what counts as mud: here all that is
  finer than 0.062 mm, silt and clay. Wu et al. count clay alone, and silt
  with the sand. Their clay is a soil class of the layers in borings (by
  grain size and Atterberg limits), not a grain size; it is 53.8 per cent of
  the sediment in them, silt 20.1 and sand 25.8 (their supplement), so clay is
  73 per cent of the silt and clay there. Their slope, log10 of the speed
  falls by 0.0139 for each per cent of clay, turns a clay share c of the mud
  (0 to 1) into r = 10^(−1.39 c (1 − f_r)): 0.31 for c = 0.73 and f_r = 0.5,
  0.20 if all the mud acts as clay. Along the Mississippi the stage of the
  floods, the slope and the distance to the sea change together with the clay,
  so what is measured there is not of the clay alone; the data go from 51 to
  76 per cent clay. The mean speed of the bends falls below that of
  `bank_migration` alone where the plain is muddier than the belt. How mud
  grows stronger as it dries or is buried is not in it. Not together with an
  `old_bank_speed` below 1, which says the same in a coarser way.

With `bank_height` and `full_width` the bed of a bending river is all the
ground it has passed over: a bank it takes is cut down to the bed however high
it is, and goes into the load. A river no wider than a cell cuts the cells of
its course only. `bank_height = false` gives the earlier rule: bends cut into
uplands as fast as into the plain.

**Rivers wider than a cell.** Without `full_width` a river lays and takes on
one row of cells however wide it is, so on cells smaller than its width its
bed rises too fast and it changes its course too often (test 42: 6 times as
often on cells of a quarter of the width). With `full_width = true` the bed is
as many cells wide as the river, level across; its volume and each sediment
are kept. It does not cover standing water, the grid edges, or ground higher
than the depth in flood above the bed. Rivers as wide as a cell or narrower
give the same result with and without it.

At a change of course a river several cells wide lies in the middle of its own
level bed, which it must leave first. It goes over the bank nearest to it, at
the place where the ground beyond the bed falls most steeply, and from there
takes the steepest way, which may come back to the old bed where that lies
low. With bends it keeps its course down to the cell that rose and leaves
there; without, it leaves at the first cell from the source where the way over
the bank is steeper than that down the bed, as a river of one cell does. If no
ground beside the bed is lower (a river in a cut), it does not leave and no
change is counted: the bed rises on, and the river leaves as soon as it stands
above the ground beside it, or at another cell where it can. At a mouth bar
this is not done: on cells much smaller than the width a river that goes round
its bar often stays in its old bed. Cells of half the width or more are better
where a river builds a delta.

**Height above the plain.** With `avulsion_above_plain = true` the river
changes its course where its bed comes to stand `avulsion_depths` depths above
the plain beside it, the height Mohrig et al. (2000) compare with the depth,
instead of where it has risen so much since the course was taken. The plain is
the mean ground 2.5, 3 and 3.5 widths from the middle of the river, on the
lower side. ASSUMED for rivers in general: near Ferriday the levees of the
Mississippi (1 to 2 km wide) thin to less than 1 m at 2 to 3 km (Aslan and
Autin 1999).

**Belt down to the depth.** Without `belt_to_depth` a river lays sand only as
thick as its bed rises. With `belt_to_depth = true` the ground under the river
is worked over down to one depth of the river in flood below the bed, as in
Karssenberg and Bridge (2008): there the top of a belt lies at the height of
the river and its base one flow depth lower. The depth is the model's own;
there is no number to give.

* The ground taken out joins the load, and the same volume of belt is laid from
  the load in its place: sand and gravel, with mud by `mud_with_sand`. The
  surface does not change by it, and each sediment is kept.
* The sand comes from the river. While it fills its belt it carries less on,
  and its bed can fall for a time. Where there is too little sand the base
  reaches less deep at first and goes on down later; the ground below stays as
  it is. The log gives the volume worked over, the sand it took from the load,
  how often the full depth was reached and after how long.
* A cell is worked over once while the river stays on it, deeper only when the
  bed falls. So a belt is as thick as the depth plus the rise of the bed since
  it was lowest. When the river comes back later, it is worked over again.
* A river narrower than a cell works over its share of the cell. Use
  `full_width` where the river is wider than a cell: without it only the cells
  of the course are worked over.
* Rock of `erodibility` 0 (bedrock units) is not worked over: the belt ends on
  it. All other ground is, however hard, as rivers erode it now.
* In the result the belt belongs to the step in which it was laid: its age is
  that of the working over. The older horizons that were cut lie lower by
  `HORIZON_SHIFT` (section 5), which is written then. Read without it, the
  belt under the old surface is missing.
* Not with `[structure] fold_layers`. The depth is a mean over the width; the
  pools of bends are deeper (a limit).

**Mud in loops cut off.** Without `mud_plugs` a loop that is cut off stays
belt, sand and mud as the river laid it. In nature it is a lake that fills with
mud. With `mud_plugs = true` (only with `bank_migration` and `belt_to_depth`)
its old bed does so, by the rule of Howard (1996) as Limaye and Lamb (2013,
section 5.1) give it:

* The old bed is the ground within half a width of the line of the loop, from
  the height of the bed down to the bottom of the river, one depth. What lies
  within three widths of the nearest bank of the river just after the cutoff
  stays as it is: it fills with sand of the river's bars. The part of every
  cell that lies in the old bed is measured, not whole cells.
* The model lays the bed of a river full of belt at once, so the lake has to
  be opened first: the belt in the old bed goes back into the load, at the
  place of the cutoff. ASSUMED: no faster than the river can carry its sand in
  flood, cell after cell down the loop.
* The mud comes out of the load of the river. Where there is too little, the
  rest of the lake stays open and fills later. The mud goes there before it
  goes to the plain (ASSUMED: the lake lies lower and nearer). Howard fills
  the loop at once; the log gives how many years it took here. A lake still
  open is no way for the river and does not stop it.
* No speed goes with it: `mud_bank_speed` acts on the mud of a plug as on any
  other. Without that key the plugs change the layers and hardly the bends.
* A plug the river comes back to is worked over like other ground: its mud
  goes back into the load.

Limits: a layer of a cell holds one mixture, so in a cell that lies only partly
in the old bed the mud is mixed with the rest, and the bank there has a speed
between the two. All the mud that is left at the end of a reach can go into the
lakes on it. Reaches left at a change of course do not fill this way, nor do
loops the search for a course cuts off: they are not old beds. A second river
sees the lake as it is, a hollow.

**Mud of floods on the plain.** With `flood_mud_length` (b, m) and
`flood_mud_far_share` (C) the plain rises when the river does, less with
distance (Karssenberg and Bridge 2008, eq. 14):

    g = g_c C + g_c (1 − C) exp(−d / b)

g_c is the net rise of the river bed at the nearest cell of the river, d the
distance from its edge. Filling ground the river has just moved to is not a
rise of the river, and a bed that has fallen must first come back to where it
was. The mud is taken out of the mud the river carries, each class by its
share of it; where there is less than the plain would take, every g is smaller
in the same proportion. A cell gets the mean of the curve over its width, so
the volume is right on cells longer than b too.

* The mud comes to rest only on ground lower than the river cell nearest to
  it, never above that; not under a lake or the sea; and only where the flood,
  one depth above the bed, can come over connected ground.
* A side of the grid that the river leaves by stays as it is: it is the base
  level of the river.
* The plain between two sources belongs to the nearer river.
* `mud_with_sand` is the mud inside the bed; the mud of the plain is laid only
  outside it. Both come out of the same load.
* A river that does not rise lays no mud on its plain (a limit: its floods
  do), and mud does not get finer away from the river.

There is no default for b and C, and no rule that predicts them. Measured over
about 1500 years (Törnqvist and Bridge 2002, table 1): b 750 to 1640 m beside
the Linge (Rhine-Meuse delta), 2550 m beside Bayou Lafourche (Mississippi
delta); C is 0 for Bayou Lafourche and roughly 0.1 to 0.25 for the Linge.
Karssenberg and Bridge (2008) take 2000 m and 0.2.

| Key in `[[channel]]` | Meaning |
|---|---|
| `factor` | water of every source times this (0: the group is off) |
| `sources` | one row per source: x (m), y (m), water in flood (m³/s), then the supply of each sediment (m³/s, pores included, long-term mean) |
| `time_curve` | the water through time, times `factor` |
| `flood_share` | load of the mean year over the load of a year all in flood, above 0 to 1; not the share of days above bankfull; default 0.1 (above) |
| `mud_with_sand` | parts of mud laid on land with each part of sand and gravel; default 1 (ASSUMED; Parker et al. 2008 call it a crude value; give the share of the river at hand where it is known) |
| `avulsion_depths` | rise of the bed, in channel depths, at which the river changes course; default 0.8 (Mohrig et al. 2000); published values scatter from 0.5 to 1.1, and lie below 0.1 in the Mississippi delta, so it is ASSUMED for a given river |
| `mouth_bar_widths` | distance a mouth moves before the river goes round its bar, in channel widths, above 0; default 10 (Wright et al. 1974) |
| `bank_migration` | k, the share of the width the bank moves per year in a bend with B C = 1; default 0 (no bends). Sylvester et al. (2019) give about 0.04 to 0.13 per year for the Juruá, one of the fastest rivers known; a smaller value is the safer start |
| `old_bank_speed` | speed of the bank in ground not yet reworked by the river, as a share of the speed in its own deposits, 0 to 1; default 1 |
| `mud_bank_speed` | r, speed of a bank of mud alone as a share of the speed in the river's own belt, above 0 to 1; not given: mud slows nothing; only with `bank_migration` |
| `bank_height` | `true` (default): high banks and rock of `erodibility` 0 slow the bends, and all they take is cut; only with `bank_migration`; `false`: they do not |
| `full_width` | `true`: the bed is as wide as the river, over several cells where it is wider than one; default `false` |
| `avulsion_above_plain` | `true`: change of course by the height of the bed above the plain instead of its rise; default `false` |
| `mud_plugs` | `true`: the old bed of a loop cut off fills with mud of the river, but for what lies within three widths of its bank; only with `bank_migration` and `belt_to_depth`; default `false` |
| `belt_to_depth` | `true`: the ground under the river becomes belt down to the depth of the river; default `false` |
| `flood_mud_length` | b, m: distance over which the flood mud on the plain thins; default 0 (no flood mud) |
| `flood_mud_far_share` | C, 0 to 1: rise of the plain far from the river as a share of the rise of the river; must be given with `flood_mud_length` |

Limits: deltas are round (no levees or cohesive banks); a river crossing a
fault scarp cuts it at once (eq. 4 is for loose sediment); a course is at
least one cell wide, and without `full_width` never wider; bends are not drawn finer than a cell; tides, waves at
the mouth, plumes and evaporation are not part of the rivers (waves and
dispersion act on the delta as their own processes).

References: Aslan and Autin (1999), J. Sediment. Res. 69, 800-815;
Barnes, Lehman and Mulla (2014), doi:10.1016/j.cageo.2013.04.024;
Edmonds and Slingerland (2007), doi:10.1029/2006JF000574; Fagherazzi et al.
(2015), doi:10.1002/2014RG000451;
Engelund and Hansen (1967); Howard and Knutson (1984),
doi:10.1029/WR020i011p01659; Ikeda, Parker and Sawai (1981),
doi:10.1017/S0022112081000451; Mohrig et al. (2000), doi:10.1130/0016-7606(2000)112<1787:IAAAFF>2.0.CO;2;
Karssenberg and Bridge (2008), Sedimentology 55, 1717-1745;
Paola, Heller and Angevine (1992), doi:10.1111/j.1365-2117.1992.tb00145.x;
Parker (1978), doi:10.1017/S0022112078002487; Törnqvist and Bridge (2002),
Sedimentology 49, 891-905; Parker et al. (2007),
doi:10.1029/2006JF000549; Parker et al. (2008),
doi:10.1111/j.1365-3091.2008.00962.x; Soulsby (1997); Sylvester, Durkin and
Covault (2019), doi:10.1130/G45608.1; Wilkerson and Parker (2011),
doi:10.1061/(ASCE)HY.1943-7900.0000352.

## 4z7. Turbidity currents

A `[[channel]]` group with `event_period` and `event_duration` (both above 0)
is a turbidity current: a short flow under water, one every `event_period`,
lasting `event_duration` (`sedarch/processes/turbidity.py`; tests:
`validation/turbidity_benchmarks.py`). The events of a step are
floor(t_end / event_period) − floor(t_begin / event_period), t from the start
of the run; each source of the group has its current in each of them.

**The current.** It is layer-averaged (thickness h, velocity U, volume
concentration C_i of each size, mean turbulent kinetic energy K, width B) and
steady: the four-equation model of Parker, Fukushima and Pantin (1986),
integrated down a path, with for several sizes and a changing width

```
d(UhB)/dx      = e_w U B                                          water
d(U C_i h B)/dx = B D_i,   D_i = w_i (F_i E_i − r0_i C_i)         each size
(h/U) dU/dx    = [Ri S − e_w (1 + Ri/2) − u*²/U² − R g h ΣD_i / (2U³)
                  + Ri (h/B) dB/dx] / (1 − Ri)                    momentum
dK/dx          = [e_w (1 − Ri) U²/2 + u*² − e_w K − β K^1.5/U
                  − R g h Σ w_i C_i / U − R g h ΣD_i / (2U)] / h    energy
```

Ri = R g ΣC_i h / U², R = 1.65, S the slope, w_i the settling speed
(Soulsby 1997), F_i the share of size i in the bed, u*² = α K with α = 0.1,
e_w = 0.00153 / (0.0204 + Ri), r0 = 1 + 31.5 (u*/w)^−1.46 (u*/w taken not
below 5, ASSUMED) and β = [e_w (1 − Ri − 2c/α)/2 + c] / (c/α)^1.5, c the bed
friction `drag`. The entrainment of sand and coarser sizes (0.062 mm and up)
is that of Garcia and Parker (1993):
E = A Z⁵ / (1 + A Z⁵/0.3), A = 1.3·10⁻⁷, Z = (u*/w) Rp^0.6,
Rp = √(R g d) d / ν. Their data cover Rp of about 1.2 to 37: gravel is an
extension, and it is taken up far more readily than is likely.

**Mud** (finer than 0.062 mm) is cohesive and erodes by the law of
Partheniades (1965) in the form of Ariathurai and Arulanandan (1978):

```
E_m = M (τ_b / τ_c − 1)   for τ_b > τ_c, else 0        [kg m⁻² s⁻¹]
τ_b = ρ u*²                                            [kg m⁻³ · m² s⁻² = Pa]
```

ρ = 1000 kg/m³. E_m over the density of the grains (2650 kg/m³) is a volume of
grains per area and time (m/s), the unit of w_i E_i, so that for mud
D_i = F_i E_m / 2650 − k w_i r0_i C_i (k: below). A bed of mud and sand gives each size its
share F_i by mass (ASSUMED; there is no mud share at which the whole bed turns
cohesive). The basement is loose sediment to a current: its mud erodes by the
same law with the same τ_c and M; a mudstone or a consolidated clay is
stronger than that.

**Settling of mud.** Mud settles whatever the stress, but what has just
settled is loose, and the current takes it up again:

```
E_l = M_l (τ_b − τ_l)   for τ_b > τ_l, else 0          [kg m⁻² s⁻¹]
k   = max(0, 1 − E_l / (2650 S)),   S = Σ w_i r0_i C_i over the mud sizes
```

k is the share of the settling mud that stays, the same for each size
(ASSUMED). So mud comes to rest where the current is weak or carries much of
it, and passes on where the current is strong. That mud settles and is eroded
at the same time, without a critical stress for deposition, is the view of
Sanford and Halka (1993), Winterwerp (2007) and Winterwerp et al. (2012);
other laboratory work finds a critical stress for deposition of 0.03 to
0.06 Pa (Ha and Maa 2009). Both leave little mud under a stress well above
0.1 Pa. The defaults of τ_l (`fresh_mud_stress`, 0.10 Pa) and M_l
(`fresh_mud_rate`, 0.09 kg N⁻¹ s⁻¹) are the values for the mud of one lake
(Lake Apopka, Florida; Mehta, Coastal Wiki, eq. 32), ASSUMED for marine mud.
In clouds in basins and at the ends of currents all mud settles.

Mud in the sea often settles in flocs, faster than its single grains. The
settling speed follows from the diameter alone (Soulsby 1997), so a floc is
stated today by the diameter of the quartz grain that settles as fast (1 mm/s:
0.036 mm). Mud ends at 0.062 mm, 3 mm/s. Every process then takes that
diameter.

The defaults, τ_c = 0.7 Pa and M = 7·10⁻⁵ kg m⁻² s⁻¹, are ASSUMED: the
geometric middle of the ranges 0.1 to 5 Pa and 10⁻⁵ to 5·10⁻⁴ kg m⁻² s⁻¹
that Winterwerp et al. (2012) give as typical of the literature. The papers
of Partheniades and of Ariathurai and Arulanandan were not read. Both values
vary widely from mud to mud: give your own where you know them.

Extensions to the papers, all ASSUMED: the term in dB/dx (conservation in a
layer of varying width); several sizes, each with its own flux and terms
summed; near Ri = 1 the current jumps at Ri = 0.95 to the subcritical state
with the same water, sediment and momentum.

**Slow currents** (Ri above 1). Their thickness is set from downstream, by the
balance of momentum solved from the end of the path up,

```
d(U² h B + g' h² B / 2)/dx = g' h B S − u*² B + (g' h² / 2) dB/dx,   g' = R g ΣC_i
```

while water, sediment and K are carried down the path; the two are repeated
until they agree to 1 % (at most 20 times; where they do not agree by then the
last is taken). On a constant slope this tends to
Ri S = u*²/U² + e_w (1 + Ri/2). A current whose turbulence has died takes up
nothing more and only settles (ASSUMED: friction c U²).

**Spill over banks.** Where there is ground on both sides, within the width of
the current (at least one cell), that rises more steeply across the path than
the path falls, a current thicker than the bank spills. Per metre of bank

```
q = (2/3)^1.5 √g' E^1.5,   E = h − bank + (U sin a)² / (2 g')
```

leaves (critical flow over a broad crest), the last term only at the outer bank
of a bend by the angle a. It comes from the layer above the bank: that share of
the water, and of each size the share in that layer by the profile of Rouse
(1937; bed level at 0.05 h, ASSUMED). It keeps its speed and goes on as a
current of its own, by its own way, and may divide again; parts whose ways meet
join. Both parts must hold at least 5 % of the load of the event (ASSUMED);
smaller spills are gathered along the bank until they do. Nothing spills to
where there is no water beyond the bank. The rate is an upper
bound where water stands over the bank already, so on straight reaches a
current probably loses its top too early. A channel narrower than about a cell
is not on the map: nothing spills there.

**Inflow.** The source gives the water and the sediment discharge (m³/s of
grains, without pores). K starts at c_D U²/α. Without `source_thickness` the
thickness is that of Ri = 0.2 (ASSUMED); without `source_width` the width is
one cell. The sediment must be at most 0.3 of the volume (ASSUMED). A source
that is not under water sends no current.

**Water depth** (ASSUMED rules). A current under water is not thicker than
the water over it.

- At the source: an inflow thicker than the depth H is made H thick and
  widened from w to w (h / H)^1.5, at the same discharges and Richardson
  number; the log says so once. A source never widens beyond the longer side
  of the grid: where that would be needed, the source's first current stops
  the run with the file and line of `sources`, and a later one (the water over
  the source has become shallower, for example under its own deposit) does not
  form, as at a dry source. Its water and sediment are then not supplied.
- Along the path: where the current is as thick as the water it takes up no
  water (e_w = 0) and spreads to the width Q / (U H) at the same fluxes. It
  ends where that is wider than the longer side of the grid, or at ground at
  the sea surface.

**Ground that rises** (ASSUMED, from an energy balance without losses). A
current runs at most U²/(2g') + h/2 = h (1 + 1/Ri) / 2 up from the lowest
ground it has passed, with g' = R g ΣC_i: at higher ground it ends and what it
carries settles. A current therefore does not climb out of a hollow deeper
than this that it or an earlier one has worn; it fills it.

**Path.** The steepest way down from the source, straight on where the floor
is flat; a hollow shallower than the inflow thickness is crossed. The path is
taken anew from the source once deposit or erosion has changed the bed of a
cell of it by half the inflow thickness (ASSUMED), and at the start of a
(sub-)step in which other processes or the tectonics have changed the
surface. The current spreads at `spreading_angle` to each
side where the ground lets it and follows a valley narrower than that, the
valley walls being the ground above the top of the current.

**Bed.** Each cell of the path gets, over the event, what the sediment flux
loses between its upstream and downstream side, divided by 1 − porosity
(`[compaction]` initial porosity where given, else 0.4), across the width of
the current. Erosion takes from the layers size by size; where they lack,
from the basement, which gives its own mixture, and what the current does not
take stays as a layer. Ground above the top of the current gets nothing, and no
cell is laid higher than that top: what finds no room there stays in the
current and settles farther on, so no current builds its bed above the water.
Rock of a `[[bedrock_unit]]` of `erodibility` 0
gives nothing: a current takes the deposits on it and, where it is bare,
nothing; other values of the factor do not change what a current takes.

**End.** The current ends where it has died (K or U near 0), in a hollow too
deep to cross, at ground it cannot run up, where it no longer fits in the
water, or at the edge of the grid. Only what it carries over the edge leaves
the model.

- In a closed basin it makes a cloud. The cloud of a size with settling speed w
  loses water at w A, A its area at its top, so its top rises at Q/A − w until
  the event ends or it reaches the sill. All that settles is laid in the cloud:
  nearest the entry first, the coarse first (as at a river mouth, section 4z6),
  the rest in proportion to the depth of the cloud. When the cloud is full,
  what does not settle goes on over the sill as a current of its own, if it is
  at least 5 % of the load of the event (else it stays; ASSUMED). The current is
  held by the level at half the event (ASSUMED). Currents that end in the same
  basin share one cloud.
- On open ground it settles around the end up to the top of the current, and
  what is still in the water then over the sea floor around in proportion to
  the depth of the water left above the new bed (ASSUMED).

The log gives, per source, the volumes supplied, eroded, laid down (of it in
closed basins and around ends on open ground) and lost over the edges.

**Many events.** Events are applied together only while the bed changes by
less than a tenth of the current's thickness (ASSUMED); with many events per
step the run takes longer in proportion. Where the path is near a change (a
deposit at a source nearing the sea surface, a strongly eroding open slope)
the result depends on how the events are grouped, by tens of percent.

The same holds where the current divides over its banks. Which way it divides
depends on small differences of the bed, so over several events a change of the
starting bed by a millionth of a metre can change the volume of the bed change
by about 30 % (a strong source in shallow water, benchmark 13; without
division the parts of the events matter by less than 5 %). Take such a run as
one of several likely outcomes, and compare runs by their pattern, not cell by
cell.

**Cell size.** What goes over a bank depends on how well the cells show the
channel: on the map of Navy Fan (example 13) the same muddy current left 0.8,
2.5 and 10.5 million m³ on the upper fan with cells of 500, 250 and 125 m. Try a finer grid before the shares are
read as numbers.

| Key in `[[channel]]` | Meaning |
|---|---|
| `event_period` | time between events (ka), above 0 |
| `event_duration` | length of an event (s), above 0 |
| `sources` | one row per source: x (m), y (m), water discharge (m³/s), then the discharge of each sediment (m³/s of grains) |
| `factor` | water and sediment of every source times this (0: the group is off); default 1 |
| `time_curve` | water and sediment through time, times `factor` |
| `drag` | bed friction c_D*, 0.001 to 0.03; default 0.004 (the value of Parker et al.'s example) |
| `spreading_angle` | half angle of spreading where unconfined, degrees, 0 to 45; default 5 (ASSUMED) |
| `source_width` | width of the inflow (m); default one cell; wider where the inflow would not fit in the water |
| `source_thickness` | thickness of the inflow (m); default from Ri = 0.2; at most the water depth |
| `mud_critical_stress` | τ_c of mud (Pa), above 0, at most 100; default 0.7 (ASSUMED) |
| `mud_erosion_rate` | M of mud (kg m⁻² s⁻¹), 0 to 0.1; default 7·10⁻⁵ (ASSUMED); 0: the mud of the bed is not eroded (mud that settles is still taken up again) |
| `fresh_mud_stress` | τ_l (Pa), 0 to 100: above it the current takes up again the mud it has just laid; default 0.10 (one lake in Florida, ASSUMED for marine mud) |
| `fresh_mud_rate` | M_l of that mud (kg N⁻¹ s⁻¹), 0 to 100; default 0.09 (the same); 0: all mud that settles stays |

A wrong or missing value stops the run with the file, the line and the key.

Note on the discharges: a source is a flow through `source_width` times a
thickness that must fit in the water. A large water discharge with little
sediment (say 10⁶ m³/s holding 1 m³/s of sand) asks for a current kilometres
thick and is refused; real turbidity currents are concentrated far more
(0.1 to some percent of sediment).

Limits: the current is steady (no head, no build-up or waning), builds no
levees of its own shape, no Coriolis force and no plunging from a river mouth; bedforms do not
change the friction; mud forms no flocs on its way; the basement cut by a current is not hard rock, except
that rock of `erodibility` 0 is not cut at all.

References: Ariathurai and Arulanandan (1978), J. Hydraul. Div. ASCE 104,
279-283 (not read); Garcia and Parker (1993), J. Geophys. Res. 98, 4793-4807;
Ha and Maa (2009), Mar. Geol. 265, 120-129 (summary read); Lamb, Toniolo and
Parker (2006), Sedimentology 53, 147-160 (abstract read); Mehta, Sediment
deposition and erosion processes, Coastal Wiki (read December 2026); Parker, Fukushima and Pantin (1986), J. Fluid Mech. 171, 145-181;
Partheniades (1965), J. Hydraul. Div. ASCE 91, 105-139 (not read); Reece,
Dorrell and Straub (2024), Nat. Commun. 15, 2075; Rouse (1937), Trans. ASCE
102, 463-543 (not read); Sanford and Halka (1993), Mar. Geol. 114, 37-57
(summaries read); Soulsby (1997); Toniolo, Lamb and Parker (2006),
J. Sediment. Res. 76, 783-797 (abstract read); Winterwerp (2007), Proc. Mar. Sci. 8, 209-226
(first page read); Winterwerp et al. (2012), J. Geophys. Res. 117, C10036.

## 5. Results (`.grid`)

```
TITLE = "..."
SED_DIAMETERS =  20 10 5 1
CELLSIDE = 100
XORIGIN = 0
YORIGIN = 0
ROTATION = 0
                                ! blank line before each time step
TIME = 0                        ! initial state
SEALEVEL = -50
BATHYMETRY =
  <ny rows of nx values>
SED1 =
  <ny rows of nx values>
SED2 = ...
[TECTONICS = ...]
[FAULT_THROW = ...]             ! models with faults
[FAULT_BURIED = ...]            ! with stack_thrusts (0)
[FLEX_DEFLECTION, THERMAL_SUBS] ! with flexure, thermal subsidence (0)
[SALT_THICKNESS, SALT_ROOF]     ! with salt (m)
[EROSION, EXHUMATION]           ! with [maps] erosion = true (0)
[every other map of the steps]  ! 0: no value yet (see below)

TIME = 20                       ! then once per step
SEALEVEL = ...
SURFACE_P20 = ...
SED1 = ... SEDn = ...
[WAVE_ERG_MAP, WAVE_ERGVX_MAP, WAVE_ERGVY_MAP]               ! with waves (W/m; W/m2 with transport = "shoreface")
[WAVE_CUR_VX_MAP, WAVE_CUR_VY_MAP]                          ! with wave currents (m/s)
[WAVE_HEIGHT]                                               ! with waves (m, root mean square)
[SFLOW_DISCHARGE_MAP, SFLOW_DEPTH_MAP]                      ! with sheet flow (m3/s, m)
[LD_DISCHARGE, LD_EROSION, LD_DEPOSITION]                   ! with landform dynamics (m3/s, m, m)
[HEE_DEPOSIT, HEE_EROSION, HEE_FLOW_DEPTH, HEE_SPEED]       ! with high-energy events (m, m, m, m/s)
[WAVE_BED_SPEED]                                            ! with a bed_speed_curve (m/s, of the significant height)
[TURBIDITY_MAP]                                             ! with a clarity_curve or a clastic_rate rule (m/ka)
[PELAGIC_MAP]                                               ! with pelagic rain (m)
[SLOPE_FAILURE_MAP]                                         ! with slope failure (m, - scar, + lobe)
[EXPOSURE_MAP, KARST_MAP]                                   ! with karst (ka above the sea, m dissolved)
[CEMENT_MAP]                                                ! with cementation (m cemented)
[TIDE_VELOCITY_MAP]                                         ! with tides (peak m/s)
[TOC_MAP, OXYGEN_MAP]                                       ! with organic matter (wt %, 0-1)
[PRODUCER_name, SUITABILITY_name, PRODUCTION_name, LIME_MUD] ! with producer communities, after the other maps (0-1, 0-1, m, m)
[ENV_FLOW_SPEED, ENV_FLOW_X, ENV_FLOW_Y, ENV_SUSPENDED, ENV_SETTLED, ENV_LIGHT, ENV_ENERGY, ENV_TEMPERATURE, ENV_SALINITY, ENV_NUTRIENTS, ENV_OXYGEN] ! with environment fields, as given, after LIME_MUD (m/s, kg/m3, m, 0-1)
[AEOLIAN_FLUX, AEOLIAN_EROSION, AEOLIAN_DEPOSITION, AEOLIAN_DUST] ! with wind (m3/m/a, m, m, m)
[BEDROCK_UNIT_MAP]                                          ! with bedrock units (unit at the top of the rock)
[PROV_<NAME>]                                               ! with [provenance], one per source (0-1)
[ENV_CLASS]                                                 ! with [paleoEnvironment.classes] (code 0-13), before FACIES
[FACIES]                                                    ! with [[facies]] (class of the deposit, 0 none)
[ACCOMMODATION, A_TO_S, SYSTEMS_TRACT]                      ! with [sequence] (m, ratio, tract code 0-4)
[TECTONICS]                                                 ! when present
[FAULT_THROW = ...]
[FLEX_DEFLECTION = ...]         ! with flexure (m, + down, since the first run)
[THERMAL_SUBS = ...]            ! with thermal subsidence (m, + down)
[SALT_THICKNESS, SALT_ROOF]     ! with salt (m)
[FAULT_BURIED = ...]            ! with stack_thrusts (m)
[EROSION, EXHUMATION]           ! with [maps] erosion = true (m)
[HORIZON_SHIFT = ...]           ! with compaction, lateral motion, fold_layers or belt_to_depth, last step only
[HORIZON_DX, HORIZON_DY]        ! with lateral motion of faults or horizontal motion (m), last step only
[BACKSTRIP_THICKNESS, BACKSTRIP_SUBSIDENCE] ! with [backstrip] (m), last step only
[CEMENT_FRACTION = ...]         ! with [cementation] (0-1), last step only
[NET_TO_GROSS, NET_THICKNESS, CONNECTED_FRACTION] ! with [[facies]] (0-1, m, 0-1), last step only
[NET_BODY = ...]                ! with [[facies]] (body rank per step), last step only
```

Every map of the steps is in the initial state too, from the first layer
on: a map the run writes in its steps and that has no value at the start
(waves, landform dynamics, sequence, facies, classes and the like) is
written there as 0, which means "no value yet". The parts of each source
(`PROV_<NAME>`) are of the deposit, as `SEDn`, and are not written there;
nor are the records of the last step only. With `continue_from` the maps
are added to the last layer of the earlier result, the start of the run,
with the values that layer had in the earlier result where it had them.
Within a layer the order of the maps may differ between versions: read
them by name.

- One block per time step; block k is layer k of the stratigraphy. The surface
  is the surface at the end of the step; `SEDi` is the fraction of sediment
  type i in the deposit of that step.
- Grids are written as ny rows, south row first.
- In a text result the surfaces (`BATHYMETRY`, `SURFACE_<time>`) have 9
  significant digits, which keep the 32-bit value exactly; `SED<i>` have 3
  decimals.
- A result that is cut off is refused: the last step must hold the records of
  the steps before it, and a text file must end with a line end. If only the
  map of a process is missing in the last step there is a warning, because a
  later stage of a run may leave that process out. A file cut after its last
  complete step, where only the maps written once at the end are missing,
  cannot be recognised.
- Surfaces are written without the tectonics: a surface lies at its values
  plus the `TECTONICS` of its step, whatever the `[structure]` order.
- `FAULT_THROW` is the vertical displacement of all faults in that step (m,
  + up; summed over its sub-steps), already included in `TECTONICS`.
- `FLEX_DEFLECTION` and `THERMAL_SUBS` are the cumulative flexural
  deflection and thermal subsidence (m, positive down) at the end of the
  step, already included in `TECTONICS` (section 4b).
- `BEDROCK_UNIT_MAP` (with `[[bedrock_unit]]`): the unit at the top of
  the rock at the start of the step's transport (1, 2, ... in file order;
  0 below all bases; section 4l).
- `PROV_<NAME>` (with `[provenance]`; one per source, in the order of
  the sources): the part (0 to 1) of the deposit of the step from that
  source; `SED<i>` are summed over the sources (section 4o).
- `FACIES` (with `[[facies]]`): the class (1, 2, ... in file order; 0
  none) of the deposit of the step. After the last step `NET_TO_GROSS`,
  `NET_THICKNESS`, `CONNECTED_FRACTION` (maps) and `NET_BODY` (one grid
  per step, as `CEMENT_FRACTION`): section 4p.
- `ACCOMMODATION`, `A_TO_S` and `SYSTEMS_TRACT` (with `[sequence]`):
  the accommodation made in the step, its ratio to the deposit of the
  step and the systems tract of the step where it left 1 cm or more
  (section 4t).
- `FAULT_BURIED` (with `stack_thrusts`): the sediment thickness (m) of the
  footwall columns buried under thrust sheets since the start of the run,
  at the node where each was covered (section 4).
- `EROSION` and `EXHUMATION` (with `[maps] erosion = true`): the thickness
  (m) the transport processes took off the surface in the step (where they
  lowered it; their net change, so a node eroded and refilled in one step
  counts the net only) and its sum since the start of the run (the
  exhumation: rock and sediment removed). Both move with the columns under
  lateral motion of faults.
- `FAULT_BURIED`, `EROSION` and `EXHUMATION` count from the start of the
  run: `continue_from` does not carry them on.
- With `fold_layers` `HORIZON_SHIFT` also holds how far each horizon moved
  apart from the surface as the faults folded it (section 4); folding
  raises horizons as well as lowering them, so it may be negative. The
  result does not record `fold_layers`: the export takes a negative value
  as folding and keeps the shift as it is; with compaction alone (never
  negative) it keeps the estimated part after an earlier step (section 6,
  ParaView series) at 0 or more.
- `HORIZON_SHIFT` (with compaction; grids, one per time step, written once
  after the last step): how far (m) each surface of the result sank, from
  when it was written to the end of the run, as the sediment below it
  compacted. A horizon at the end of the run lies at its surface plus the
  `TECTONICS` of the last step (the whole movement of the run: the
  surfaces are written without it) less its `HORIZON_SHIFT`, then cut by
  the later
  surfaces. Where erosion cut a surface, its shift stops growing (the later
  surfaces mark the horizon there). The export (section 6) applies it.
  With lateral motion of faults it is also written, as the surface written
  less the horizon that lies at the node at the end of the run (moved
  there with the columns; either sign), so the same rule gives the
  horizons.
  With `belt_to_depth` of a river it is written too, and holds how far each
  surface sank where the river worked over the ground under it.
- `HORIZON_DX`, `HORIZON_DY` (with lateral motion of faults; written with
  `HORIZON_SHIFT`): how far (m, x east, y north) the deposit of each step
  that lies at a node at the end of the run has moved since it was
  written. Its composition is the `SED<i>` of its step at the node it was
  written at, (ix, iy) less the offset in cells. The export,
  `continue_from`, the example scripts and the GUI Check tab apply it.
  Where columns joined (section 4) the thickness is that of all of them,
  the composition that of the column whose place it is (a limit).
- `BACKSTRIP_THICKNESS`, `BACKSTRIP_SUBSIDENCE` (with `[backstrip]`;
  grids, one per time step of the run, the initial block not counted,
  written once after the last step): the decompacted thickness of the
  deposit at the end of each step and the tectonic subsidence since the
  start of the run (m, positive down; section 4k). `continue_from` does
  not carry them on: a continued run backstrips its own steps, with the
  layers of the earlier run in the column.
- `CEMENT_FRACTION` (with `[cementation]`; grids, one per time step of the
  run, the initial block not counted, written once after the last step):
  the cemented part (0 to 1) of what is left of the deposit of each step
  at the end of the run (`SED<i>` gives each layer as it was laid down).
  `continue_from` rebuilds the columns from the `SED<i>` of the result, so
  the cement of earlier steps is not carried on.

### Binary results (`.gridb`)

The same keywords and values as the text result, each value a 32-bit float,
so nothing is rounded and the file is smaller. A `.gridb` result can be used
wherever a `.grid` result can (`continue_from`, maps, the GUI viewer).
`sedarch.io.gridb.gridb_to_text` turns it into text.

Layout, little-endian:

| Part | Contents |
|---|---|
| header | 8 bytes `SEDGRIDB`, uint32 version (1) |
| record | uint8 kind, uint16 keyword length, keyword bytes, then the data |
| kind 0 | blank line (separates time steps) |
| kind 1 | number: float32 |
| kind 2 | vector: uint32 n, n float32 |
| kind 3 | grid: uint32 nx, ny, then ny rows of nx float32 (south row first) |
| kind 4 | grids: uint8 as-column, uint32 nx, ny, nz, then nz grids |
| kind 5 | raw data: uint32 nw, then nw times (nx, ny, nz and nz grids) |
| kind 6 | curve: uint32 n, n pairs (x, y) float32 |
| kind 7 | string: uint32 length, bytes |
| kind 8 | strings: uint8 as-column, uint32 count, count times (uint32 length, bytes) |
| kind 9 | rows of numbers: uint32 lines, each (uint32 n, n float32) |
| kind 10 | text line: uint32 length, bytes |

Continuing from a `.gridb` result starts from the unrounded state, so it can
differ slightly from a run continued from the text result.

## 6. Export for ParaView, NetCDF, reservoir and mapping programs

A result can be exported at the end of a run (`export = ["output/x.pvd", "output/x.nc"]` in the run file). The output name chooses the format (`sedarch/io/result_export.py`):

| Name | Contents |
|---|---|
| `x.pvd` | ParaView time series (open `x.pvd` in ParaView). One VTK structured grid per written time step in the folder `x_vts/` (`x_0000.vts`, ...) with the layers deposited until then, the surfaces eroded by the surfaces written up to that step; and one sea-level plane per step (`x_sea_0000.vts`, ...). With `export_every`, every n-th step and the last one |
| `x.vts` | VTK structured grid of the final state (all layers) |
| `x.nc` | NetCDF, classic 64-bit offset format (CDF-2), CF-1.8 attributes; all time steps in one file |

The surfaces of a result are written without the tectonics (section 5).
Every exported horizon is placed at its position at the end of the step
shown: raised by the `TECTONICS` of that step at its node (the last step
for `.vts`, the NetCDF `horizon` and the reservoir and mapping formats;
step t for the grid of step t in the `.pvd` series), in the frame of
`SEALEVEL`. Erosion between horizons is found before that, since each
column moves as a whole. With lateral motion `TECTONICS` stays with the
grid (the plate under the moving ground) and is added at the node. A
result without `TECTONICS` (no structure) is exported as written. Only the
NetCDF `surface` variable keeps the surfaces as written, without
`TECTONICS`.

VTK grids (XML, appended raw binary, little-endian):

- Points are the grid nodes in world coordinates (`XORIGIN`, `YORIGIN`, `ROTATION` clockwise, `CELLSIDE`; double precision); the k-th layer of points is surface k (k = 0: bathymetry), eroded by the later surfaces (and lowered by `HORIZON_SHIFT` with compaction; for the state at an earlier step, by the part of the shift that came before it), raised by the `TECTONICS` of the step of the grid. Point data: `ELEVATION`.
- Cell k lies between surfaces k and k + 1 and holds the layer deposited in step k + 1. Cell data: every per-step map of the result (`SED1`…, `TECTONICS`, `WAVE_*_MAP`, …), each the mean of the four node values; `THICKNESS` (m), `DEPOSITION_TIME` (ka), `LAYER` (1, 2, ...); with sediment fractions, `DOMINANT_SED` (1 = SED1, ...; 0 = none) and `MEAN_DIAMETER` (fraction-weighted mean of `SED_DIAMETERS`, mm). Layers removed by erosion have `THICKNESS` 0 (use a ParaView *Threshold* on `THICKNESS` > 0 to hide them).
- Time step 0 (before the first step) is the bathymetry as one layer of flat cells holding the base fractions.
- Field data: `TIME` (ka) and `SEALEVEL` (m).

NetCDF (`x.nc`), dimensions `x`, `y` (nodes) and `time`:

| Variable | Dimensions | Contents |
|---|---|---|
| `x`, `y` | `x`, `y` | distances along the grid rows/columns from the grid origin (m) |
| `time` | `time` | time of each step (ka) |
| `x_world`, `y_world` | `y, x` | world coordinates of the nodes (m) |
| `sealevel` | `time` | sea level (m) |
| `surface` | `time, y, x` | surface written at the end of the step (step 0: bathymetry), not eroded, without `TECTONICS` (its elevation at that time is `surface` + the `TECTONICS` of the step) |
| `horizon` | `time, y, x` | the same surface eroded by all later surfaces, lowered by `HORIZON_SHIFT` and raised by the `TECTONICS` of the last step (final stratigraphy, where it lies at the end of the run) |
| `thickness` | `time, y, x` | final thickness of the layer deposited in the step (step 0: 0) |
| `SED1`, …, other maps | `time, y, x` | the per-step maps of the result, unchanged; missing values are NaN (`_FillValue`) |

Global attributes: `title`, `cellside`, `xorigin`, `yorigin`, `rotation`, `sed_diameters`. ParaView opens the file with its *NetCDF Reader* (CF): a 2D grid in grid coordinates with all variables and one time step per step (choose that reader if ParaView offers another one); other programs (Python `xarray`/`netCDF4`/`scipy`, QGIS, ...) read it as well.

### Reservoir and mapping formats (`.grdecl`, `.zmap`, `.cps`, `.csv`, `.xyz`)

These hold the final state: the layers and horizons as they lie at the end
of the run (`sedarch/io/result_export.py`). Horizon k is the surface
written at the end of step k (k = 0: the bathymetry), eroded by the later
surfaces, lowered by compaction (`HORIZON_SHIFT`) and raised by the
`TECTONICS` of the last step, as in the VTK grids; layer L lies between
horizons L − 1 and L and holds the deposit of step L.
With lateral motion the values of a layer are those of the node it came
from.

| Name | Contents |
|---|---|
| `x.grdecl` | Eclipse corner-point grid (ASCII GRDECL, for Petrel, ResInsight, OPM, Eclipse and other reservoir programs) |
| `x.zmap` | ZMAP+ grid of the top horizon; every horizon in `x_zmap/` (`x_0000.zmap` = bathymetry, ...) |
| `x.cps` | CPS-3 grid of the top horizon; every horizon in `x_cps/` |
| `x.csv` | one row per node and layer: `ix`, `iy`, `x`, `y`, `layer`, `time_ka`, `top`, `base`, `thickness` (m), `porosity` (when known, as `PORO` below), then every map of the step of the layer (`SED1`…, `FACIES`, `PROV_`…, …; empty where missing), and `NET_BODY` with `[[facies]]` |
| `x.xyz` | the horizons as points, one per line: `x y z horizon` (world coordinates, elevation in m, horizon 0 = bathymetry); no header |

Corner-point grid (`x.grdecl`):

- One cell per grid node and layer: `SPECGRID` nx ny nz, I west–east along
  the grid rows, J south–north, K = 1 the layer of the last step (top) down
  to K = nz the layer of the first step. Cells are centred on the nodes:
  the pillars (`COORD`) stand at the cell corners, half a cell from the
  nodes (the grid is one cell side wider and longer than the node grid),
  in world coordinates (`XORIGIN`, `YORIGIN`, `ROTATION`), vertical, from
  the top horizon to the bathymetry (at least 1 m long).
- `ZCORN`: the depth of each horizon at a corner is the mean of the
  horizon at the (up to four) nodes around it, so neighbouring cells share
  their corners and a layer that thins out at a node thins out between the
  cells. Depths are in m below elevation 0, positive down (`MAPUNITS` and
  `GRIDUNIT` METRES), to 1 mm.
- `ACTNUM`: 1 where the layer is 1 cm thick or more at the node, else 0.
  Thin and eroded layers are inactive cells of no thickness; connect the
  layers across them with `PINCH` in the simulation deck.
- Cell properties (0 in inactive cells): `PORO` (when the porosity law is
  known: that of `[synthetic]`, else of `[compaction]`): the mean over the
  layer of φ₀ exp(−z / c), z the depth below the top horizon, φ₀ and c
  weighted by the grain fractions `SED<i>` of the step's deposit (a
  constant φ₀ without decay lengths); `SED1`…`SEDn` (fractions); `DOMSED`
  (1 = SED1, ...) and `MEANDIAM` (mm), as in the VTK grids; `DEPTIME`
  (ka) and `LAYER`; with `[[facies]]`, `FACIES` (class, 1 = the first
  table), `NTG` (1 in the net bodies, 0 elsewhere) and `NETBODY` (rank of
  the body, from `NET_BODY`); with `[provenance]`, `PROV1`… (the part from
  each source; the header comments name them). The header comments also
  give the grain diameters.

ZMAP+ (`x.zmap`): header `@HORIZON_<k> HEADER, GRID, 5`, field width 15,
null value 1.0E+30, 4 decimals; nodes ny (rows) × nx (columns) from
`XORIGIN`, `YORIGIN` to the last node; the values column by column from
the west, each column from the north down, five to a line. CPS-3 (`x.cps`):
`FSASCI`, `FSATTR`, `FSLIMI` (x, y and z limits), `FSNROW` ny nx, `FSXINC`
(cell side), `->HORIZON_<k>`, then the values row by row from the north,
each row from the west. Both are node-registered grids without rotation:
a rotated grid cannot be written to them (use `.xyz` or `.csv`).

The export does not change the result file. It reads the result file just written, so it needs `output`.

## 7. Command line, measures, ensembles and calibration

```
python -m sedarch [--set key=value ...] [--measures file.toml] run.toml [run2.toml ...]
python -m sedarch [--set key=value ...] --restart file.ckpt run.toml
python -m sedarch --ensemble ensemble.toml
```

**`--restart file.ckpt`** continues the run of the run file from a
checkpoint written by its `[checkpoint]` table (section 4q).

**`--set key=value`** changes one value of the run files as they are read,
before they are checked; it can be given any number of times. The key is
the path of the value in the run file: table names and keys separated by
`.`, and elements of arrays and of `[[...]]` tables counted from 1 in
brackets. The value is written as in TOML:

| Setting | Changes |
|---|---|
| `output='runs/a/result.gridb'` | the result file (a TOML literal string: no escapes, also for Windows paths) |
| `tide.range=6` | `range` in `[tide]` |
| `dispersion[1].factor=0.05` | `factor` of the first `[[dispersion]]` table |
| `channel[1].sources[1][5]=4e-05` | the 5th number of the first source of the first channel group (sand supply, m3/s, long-term mean) |
| `time.sealevel_curve[2][2]=-20` | the level of the second point of the sea-level curve |

A key may be new in a table that exists (it is then checked like any key);
tables and elements on the way must exist. The settings are listed at the
start of the run's log.

**`--measures file.toml`** reads the `[[measure]]` tables of the file (other
keys are ignored) and writes their values at the end of each run to
`measures.csv` in the folder of the result (`measure,value` lines; `nan`
where there is nothing to measure):

| Key | Value |
|---|---|
| `name` | name of the measure (no spaces, commas or quotes) |
| `kind` | `thickness` (mean thickness of the deposit over the region, m), `volume` (km3), `fraction` (part of the deposit made of the sediments listed), `net_to_gross` (part of the deposit in layers in which the sediments listed make at least `cutoff`), `elevation` (mean surface, m), `shoreline` (mean distance of the shoreline from the grid origin, km), `thickness_misfit` (root mean square, m, of the deposit thickness of the sediments listed less the map `map`: an observed isopach), `surface_misfit` (root mean square, m, of the surface at the end less the map `map`: an observed horizon) |
| `sediments` | sediments counted (from 1; default all) |
| `sources` | with `[provenance]`: the sources counted, a name or an array of names (default all); with `sediments`, only those sediments from those sources |
| `cutoff` | `net_to_gross`: least part of the sediments listed in a net layer (default 0.5) |
| `from` | `shoreline`: the land side, `"west"` (default), `"east"`, `"south"` or `"north"`; along each row (or column) of the region the shoreline is the first node below sea level coming from that side, and the measure is the mean over the rows that have one |
| `map` | `thickness_misfit`, `surface_misfit`: the map file (`.grid` or `.gridb`, the size of the grid; a map of another size gives `nan`); its path follows the rule of run files |
| `x`, `y` | region, in m from the grid origin (as channel sources): a number (the nearest row or column of nodes) or `[min, max]`; the whole grid when not given |

The deposit is everything above the basement at the end of the run, after
compaction, erosion and the moves of the faults; the sea level is the one
at the end.

**`--ensemble ensemble.toml`** runs a base run file many times, each member
with some of its values changed, collects the measures of every member and
says which values the measures depend on most. Example
(`examples/50_delta_supply_ensemble/ensemble.toml`, shortened):

```toml
run = "examples/50_delta_supply_ensemble/run.toml"  # base run file
output = "examples/50_delta_supply_ensemble/output/ensemble"  # members folder
method = "morris"
trajectories = 8  # 8 x (4 parameters + 1) = 40 members
levels = 4
seed = 50
threads = 4

[[parameter]]
key = "channel[1].sources[1][5]"  # sand supply (m3/s)
min = 9.82331e-06
max = 4.91165e-05

[[parameter]]
key = "dispersion[1].factor"
min = 0.01
max = 0.1
scale = "log"

[[measure]]
name = "shoreline_km"
kind = "shoreline"
```

| Key | Value |
|---|---|
| `run` | base run file |
| `output` | folder of the members (made if needed) |
| `method` | `latin_hypercube` (default), `grid`, `morris`, `list` or `calibrate` (below) |
| `members` | `latin_hypercube`: number of members (at least 2) |
| `levels` | `grid`: values per parameter (default 3; a `[[parameter]]` may give its own); `morris`: values per parameter on the Morris grid (default 4) |
| `trajectories` | `morris`: number of trajectories (default 10) |
| `seed` | seed of the random numbers (default 1): the same seed gives the same members on every computer |
| `threads` | members run at a time (default 0: one per processor core) |
| `keep_results` | keep the result of each member (default false: only its log and measures) |
| `max_runs` | `calibrate`: most members (default 100) |
| `tolerance` | `calibrate`: stop when the simplex is smaller than this part of each range (default 0.01) |
| `initial_step` | `calibrate`: the first steps from the start, as a part of each range (default 0.25) |
| `[[parameter]]` | `key` (a path as for `--set`), `min` and `max` (all methods but `list`), `scale` (`"linear"`, default, or `"log"`: values spread evenly in log10, `min` > 0), `levels` (`grid`), `values` (`list`), `start` (`calibrate`: the first guess, default the middle of the range) |
| `[[measure]]` | as for `--measures` (at least one) |
| `[[target]]` | `calibrate` (at least one): `measure` (a name of the `[[measure]]` tables), `value` (observed) and `sigma` (its uncertainty, default 1) |

Methods:

- `latin_hypercube`: each parameter's range is cut into `members` equal
  parts with one value in each, and the parts of the parameters are
  paired at random. Sensitivity: the Spearman rank correlation of each
  measure with each parameter (−1 to 1).
- `grid`: every combination of `levels` values per parameter, from `min` to
  `max` (the last parameter changing fastest). Sensitivity as above.
- `morris`: Morris elementary effects. Each trajectory starts at a random
  point of a grid of `levels` values per parameter and changes one
  parameter at a time, in random order, by `levels / (2 (levels − 1))` of
  its range (2/3 for 4 levels); `trajectories × (parameters + 1)` members.
  The elementary effect of a step is the change of the measure divided by
  the change of the parameter as a part of its range. Sensitivity:
  `mu_star` (mean of the absolute effects: how much the measure depends on
  the parameter), `mu` (mean effect, with its sign) and `sigma` (their
  standard deviation: large when the effect depends on the other
  parameters or is not linear), in measure units per whole range.
- `list`: the members take the `values` of the parameters in turn (every
  parameter gives as many). No sensitivity.
- `calibrate`: a Nelder–Mead simplex search for the values that fit the
  targets best. The misfit of a member is the mean over the targets of
  `((measure − value) / sigma)²` (10^30 for a failed member or a `nan`
  measure). The search works with each range scaled to [0, 1] (`log`
  parameters in log10) and stays in it. The first simplex is the start and
  one point `initial_step` away along each parameter. Each iteration then
  runs the reflection, expansion, outside and inside contraction of the
  worst point at once and keeps the one the Nelder–Mead rules take (a
  shrink runs the other points again); a point already run is not run
  again. Because all four run, the search takes the same path at any
  number of `threads`. It stops when every point of the simplex is
  within `tolerance` of the best, or when the next iteration would pass
  `max_runs`. For a misfit map (`thickness_misfit`, `surface_misfit`) the
  target is `value = 0`, with `sigma` the misfit the model can be
  expected to reach.

The values are written with six significant digits and the members run
with exactly those. A parameter that must be a whole number (e.g.
`time.step_count`) is used as the run file uses it (step counts are
rounded to the nearest).

Each member runs as its own `python -m sedarch` process (the program that runs the
ensemble), with `--set` for its values and its result, and `--measures`
with the ensemble file: `output/member_001/` holds its `run.log` and
`measures.csv` (and `result.gridb` with `keep_results`). Paths in the
ensemble file follow the rule of run files (the current folder, or the
ensemble file's folder with `SEDARCH_RUN_RELATIVE`); the base run file reads
its own paths as when it runs alone. The base run file is checked with the
values of the first member before any member runs. A failed member is
marked `failed` in `members.csv` and left out of the sensitivity.

Outputs in the `output` folder:

| File | Contents |
|---|---|
| `members.csv` | `member,status,<parameter keys>,<measure names>`: one line per member, its values and measures |
| `sensitivity.csv` | `morris`: `measure,parameter,mu_star,mu,sigma,rank`; `latin_hypercube` and `grid`: `measure,parameter,spearman,rank`; rank 1 is the parameter the measure depends on most |
| `members.csv` (`calibrate`) | `member,status,stage,<parameter keys>,<measure names>,misfit`, in the order run; `stage` is `start`, `reflect`, `expand`, `contract_out`, `contract_in` or `shrink` |
| `best.csv` (`calibrate`) | `kind,name,value,observed,sigma`: the best member (`member`), its misfit (`misfit`), values (`parameter`) and measures (`measure`, with the observed value and sigma of the targets) |

The log of the ensemble lists, for each measure, the parameters from the
most to the least influential; calibrating, the best misfit of each
iteration, the fit of the best member to each target and the command
that runs it.
