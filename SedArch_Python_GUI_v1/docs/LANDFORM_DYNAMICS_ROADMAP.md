# landformDynamics: roadmap

SedArch version 2 adds a separate module, **landformDynamics**: SedArch's
own landscape-to-basin (source-to-sink) module, built from the published
equations for SedArch's requirements (grain classes, sediment columns and
the analysis tools of SedArch). It sits beside
the existing processes and does not change them. A run uses it only when its
run file has a `[landformDynamics]` table, so every run in `examples/` and
`case_studies/` gives the same result as before.

## 1. Aims

- Reproduce published source-to-sink set-ups on SedArch's regular grid and
  sediment columns. The first target is the Ding et al. (2019) synthetic
  margin (GMD 12:2571).
- Keep SedArch's own strengths: grain classes, compaction, facies, sequence
  analysis, synthetic seismic and wells, checkpoints, ensembles and
  calibration all work on landformDynamics runs without changes.
- Use SedArch's own generic, descriptive key names (plain words for the
  physical quantity, as in the rest of SedArch) and SedArch's units (ka, m,
  m2/ka). No key copies another program's parameter names.

## 2. Design

### 2.1 Package

```
sedarch/landformDynamics/
    __init__.py
    settings.py     dataclasses and TOML reading of [landformDynamics.*]
    routing.py      single-flow-direction receivers, Braun-Willett stack,
                    depression filling with a fill limit, catchments
    boundary.py     edge types: slope, flat, wall, fixed
    climate.py      rain events, rain maps, orographic rain
    incision.py     the erosion laws (detachment-limited and the
                    sediment-flux-dependent laws)
    rivers.py       sediment load along the stack: erosion, alluvial
                    deposition, lake filling, delivery to the sea
    offshore.py     spreading of river sediment in the sea (step-wise
                    downslope deposition and river-sediment diffusion),
                    hyperpycnal flows
    creep.py        linear and non-linear creep on land and under the sea
    failure.py      slope failure above a critical slope
    flexure.py      Te map, Te(t), boundary conditions, flexure interval
    displacement.py horizontal displacement maps (advection of the surface
                    and the columns)
    process.py      the Process classes plugged into model/processes.py
```

The numerical kernels use numba (`sedarch/_jit.py`), with a plain-Python
fallback, as the other processes do.

### 2.2 Place in the step loop

- One process, `LandformDynamics`, runs where stream power runs now, at
  step 9. It does the following:
  1. computes the rain;
  2. routes the flow;
  3. computes erosion and the river load down the stack;
  4. deposits on land (lakes and the alluvial plain);
  5. spreads the load in the sea;
  6. runs creep and slope failure.
- The flexure and the horizontal displacement run with the structure, at
  step 5.
- `[landformDynamics]` cannot be combined with `[stream_power]` or
  `[hillslope]`. Using them together is an input error, because the same
  land would be eroded twice. Every other process (waves, growth, pelagic,
  slope failure, compaction and so on) can still run alongside it.

### 2.3 Sediment in the columns

- Eroded material is taken from the columns with its grain-class
  composition, as stream power does now.
- The load keeps that composition while it travels down the stack, and is
  laid down in the top layer where it arrives.
- `sediment` in `[landformDynamics]` names the grain classes the load is
  sorted into. The default is the composition it carries, unchanged.

### 2.4 Units

| Quantity | landformDynamics unit | Note |
|---|---|---|
| time | ka | as in the rest of SedArch |
| rain | m/a | as in `[stream_power]` `runoff` |
| `erodibility` | rate per a, with discharge (P A) in m3/a | so values from published studies that use this common form of the stream-power law apply unchanged |
| diffusivities | m2/ka | values in m2/a are multiplied by 1000 |

Published set-ups are entered by hand, or by a small case-specific script
in the case folder, from the values given in the paper or its supplement;
there is no general converter of another program's input files.

### 2.5 Naming

Keys are plain English words for the physical quantity (`erodibility`,
`floodplain_slope`, `seafloor_diffusivity`), in the style of the rest of
SedArch. No table, key, map or file name copies another program's
parameter names or input format, and no other program's code is used; the
module is written from the published equations.

## 3. Phases

Each phase ends with:
- new examples, numbered from 61 on, with their output stored;
- the full `examples/` set re-run and compared byte for byte with the
  stored output;
- the new keys added to `docs/USER_MANUAL.md` and `docs/FILE_FORMATS.md`.

### Phase 0: framework

Status: done (sedarch/landformDynamics; dotted tables in the input
reader; validation/landform_benchmarks.py).

- Create the package skeleton, the settings, and the TOML reading of
  `[landformDynamics]` with `enabled` and `boundary`.
- Plug in the process, with the input check that rejects it alongside
  stream power or hillslope.
- Add budget rows (`landform erosion`, `landform deposition`,
  `landform to sea`) and the output maps:

  | Map | Contents |
  |---|---|
  | `LD_DISCHARGE` | discharge |
  | `LD_EROSION` | erosion |
  | `LD_DEPOSITION` | deposition |
  | `LD_CATCHMENT` | catchment |

- Done when the module loads, does nothing harmful when its rates are 0, and
  all 60 earlier examples are unchanged.

### Phase 1: what the Ding 2019 case needs

Status: done; case in case_studies/ding2019_margin (NOTE.md).

| Feature | Table | Keys |
|---|---|---|
| Grid-edge behaviour: `"extrapolate"` (the slope goes on past the edge), `"closed"` (nothing leaves), `"fixed"` (edge height kept) | `[landformDynamics]` | `edge` |
| Fill closed depressions of the starting surface | `[landformDynamics]` | `fill_initial_depressions` |
| Single-flow routing on the filled surface, ordered upstream to downstream (Braun-Willett) | (built in) | (none) |
| Stop routing below a water depth | `[landformDynamics]` | `routing_depth_limit` |
| Detachment-limited incision E = K (P A)^m S^n, solved implicitly | `[landformDynamics.rivers]` | `erodibility`, `area_exponent`, `slope_exponent` |
| Incision only, or incision with deposition | `[landformDynamics.rivers]` | `deposit` (true/false) |
| Floodplain deposition: where the slope is below a threshold, a share of the load settles | `[landformDynamics.rivers]` | `floodplain_slope`, `floodplain_share` |
| Lake filling, at most a thickness per step | `[landformDynamics.rivers]` | `lake_fill_limit` |
| Offshore deposition in passes down the slope over the sea floor with its pits filled; at each pass a node passes `pass_share` of what reaches it on to lower neighbours and keeps the rest (up to sea level) | `[landformDynamics.offshore]` | `passes`, `pass_share` |
| Diffusion of the river-supplied sediment on the sea floor | `[landformDynamics.offshore]` | `spreading_diffusivity` |
| Linear creep, separate on land and under water | `[landformDynamics.creep]` | `land_diffusivity`, `seafloor_diffusivity` |

Tests:
- an analytic steady-state river profile (slope against area, S = (U/K)^(1/n)
  A^(-m/n));
- linear diffusion of a step, against the error function;
- mass conservation: erosion = deposition + sediment leaving the edges,
  within round-off.

Case: `case_studies/ding2019_margin`, with the values of the published
set-up written with the generic keys:
- 300 x 200 km; the reference run on a 1 km grid, with a full 500 m run if
  the run time allows;
- 30 Myr, 100 ka steps;
- sea level from 0 to -50 m in three 10 Myr cycles;
- rain 2 m/a;
- one subsidence map applied linearly over 30 Myr;
- `erodibility` 2e-7, `area_exponent` 0.5, `slope_exponent` 1;
- `floodplain_slope` 0.001, `floodplain_share` 0.25, `lake_fill_limit` 50 m;
- `passes` 5, `pass_share` 0.4, `spreading_diffusivity` 10 m2/a
  (10000 m2/ka);
- `land_diffusivity` 0.01 m2/a and `seafloor_diffusivity` 0.05 m2/a
  (10 and 50 m2/ka).

The run is compared with Ding's stored output (`tin.time*.hdf5`,
`sed.time*.hdf5`) and with the paper's statements:
- shoreline and shelf-edge trajectories;
- A/S cycles;
- the stacking of the five cross-sections;
- the sediment flux every 0.5 Myr.

### Phase 2: climate

Status: done. Benchmarks in validation/landform_benchmarks.py (rain
profiles, rain periods; the orographic model against its closed form over
sinusoidal terrain and against the peaks of Smith and Barstad's Fig. 3);
example 67 (orographic rain shadow); the map `LD_RAIN`.

- Rain periods with start and end times, either a uniform value or a
  `.grid` map (`[[landformDynamics.rain_period]]`: `start`, `end`, `rate`,
  `map`; the table is not called `rain`, as `rain` is the rain outside the
  periods).
- Orographic rain:
  - a linear trend with elevation (`rain_per_km`);
  - the Smith and Barstad (2004) linear model, solved by FFT
    (`[landformDynamics.orographic]`), with `wind_speed`,
    `wind_azimuth`, `buoyancy_frequency`, `moisture_scale_height`,
    `condensation_time`, `fallout_time`, `uplift_sensitivity` and
    `wet_share` (share of the time the wind blows). As built, the
    background is `rain` (or a rain period) and the sum is cut at 0 as in
    the paper (eq. 40), so `background_rate` and `max_rate` are not
    needed; the rain is worked out in every sub-step (an FFT of the grid
    is fast), so `update_interval` is not needed either. It cannot be
    used with `rain_per_km`.
- `rain_exponent`: incision grows as P^`rain_exponent` (erodibility
  K P^e; Ferrier, Huppert and Perron 2013).
- Example: an orographic range with a rain shadow.

### Phase 3: other erosion laws

Status: done. Benchmarks in validation/landform_benchmarks.py (the
steady-state slope of each law on an uplifted 1D profile against its
closed form, within 0.5 %; mass conservation of each law on a closed grid;
the erodibility over the active layer); examples 68-74 (the same
uplifting block under each law) and 75 (rock units and the active layer).

All take `[landformDynamics.rivers]` `law = "..."` (default
`"detachment"`, which keeps the results of phases 1 and 2). Here Qs is
the sediment flux and Qc = Kc (P A)^a S^b the transport capacity
(`capacity_coefficient`, `capacity_area_exponent`,
`capacity_slope_exponent`); the laws follow the literature:

| Law | Formula | Source |
|---|---|---|
| `"capacity"` | deposit or erode toward Qc | Whipple and Tucker 2002, eq. 4-5 |
| `"linear_decline"` | E = K (P A)^m S^n (1 - Qs/Qc) | Whipple and Tucker 2002, eq. 11 |
| `"parabolic"` | E = K (P A)^m S^n (1 - 4 (Qs/Qc - 1/2)^2) | Whipple and Tucker 2002, eq. 13 |
| `"abrasion"` | E = K (P A)^m S^n Qs/W (1 - Qs/Qc) | Gasparini et al. 2007, eq. 4, 27 |
| `"cover"` | E = K (P A)^m S^n Qs/W exp(-Qs/Qc) | Turowski et al. 2007, eq. 14 |
| `"saltation"` | E = K Qs/W (1 - Qs/Qc) (P A)^-1/4 S^-1/2 | Gasparini et al. 2007, eq. 20 (Sklar and Dietrich 2004) |
| width scaling | W = Kw (P A)^c, for the laws with Qs/W | `width_coefficient`, `width_exponent` |

As built:
- the names of the planned "linear_tools" and "parabolic_tools" became
  `"linear_decline"` and `"parabolic"` (the names of Whipple and Tucker
  2002), and the tools laws with the channel width were split into
  `"abrasion"` (linear cover) and `"cover"` (exponential cover); the
  parabola of Whipple and Tucker peaks at Qs/Qc = 1/2, so `tools_peak` is
  not needed;
- the new heights are solved implicitly for all nodes together, in passes
  down the network until they settle; the log counts sub-steps that did
  not settle;
- rock types: `[[bedrock_unit]]` `erodibility` multiplies the rivers'
  erodibility; `sediment_erodibility` and `active_layer` (m) blend the
  factor of the rock and of the deposits over thin deposits
  ("detachment").

### Phase 4: slopes and gravity flows

Status: done. Benchmarks in validation/landform_benchmarks.py (the
steady hillslope of non-linear creep, the hyperpycnal paths, mass
balance); examples 76 and 77.

- Non-linear creep with a critical slope (`[landformDynamics.creep]`
  `limit_slope`; Roering et al. 1999, eq. 8).
- Slope failure: the existing `[slope_failure]` process (debris flows and
  turbidity currents) runs alongside `[landformDynamics]`, so no second
  failure model was written.
- Hyperpycnal flows: river load denser than `plunging_concentration`
  plunges and runs down the sea floor to the foot of the slope, the
  first reach gentler than `bypass_slope` (instead of the planned
  `basin_floor_depth`: the slope foot follows the floor, not a depth)
  (`[landformDynamics.offshore]` `plunging_concentration`,
  `load_density`, `bypass_slope`).
- Example: a canyon-fed slope apron (77) and a non-linear creep ridge
  (76).

### Phase 5: paleoenvironment and wind-blown sediment

A main process of its own, `[paleoEnvironment]`, not part of
landformDynamics: environmental fields, producer communities with
interactions, and wind-blown sand, dunes and loess. Planned in
PALEOENVIRONMENT_ROADMAP.md.

### Phase 6: lithosphere and horizontal motion

Status: done. Benchmarks in validation/plate_benchmarks.py (the plate
against the standard flexure and the line-load solutions of Turcotte and
Schubert 2014 for a continuous and a broken plate, a fixed edge, Te maps
and a Te step against the 1-D plate equation, Te from the plate age, and
the motion scheme); examples 87 and 88. FILE_FORMATS.md sections 4b and
4b2.

- Flexure (a general plate, used when any of these keys is given; the
  existing flexure is unchanged otherwise):
  - `elastic_thickness` may be a map; the plate is solved in the
    variational form of van Wees and Cloetingh (1994);
  - instead of the planned Te = c1 sqrt(t) + c0, `plate_age` (Ma) gives Te
    as the depth of the `isotherm` (default 450 °C) of a cooling
    half-space (Turcotte and Schubert 2014, eq. 4.125; Watts and Zhong
    2000), growing as the plate ages; each load keeps the plate of its
    time;
  - edges per side `west_edge`, `east_edge`, `south_edge`, `north_edge`:
    `"open"` (the planned "free"), `"broken"`, `"fixed"` (the planned
    "pinned"); periodic sides were dropped (the solver is banded);
  - `plate_spacing` and `update_interval`.

  It is a key of `[flexure]` for any run, not only landformDynamics runs.
- Horizontal motion: `[[horizontal_motion]]` (`start`, `end`, `east`,
  `north`; numbers or maps), a main table rather than
  `[[landformDynamics.displacement]]`, since it moves the whole record.
  Semi-Lagrangian (Staniforth and Côté 1991): whole columns move, with the
  part of a cell carried on; gaps fill from the upstream side. As built,
  overlaps are not thickened: the overridden columns leave the record and
  are counted in the lateral-motion budget. There is no `up_map`:
  `[[tectonics]]` and `[[fault]]` give vertical motion. Columns keep their
  thickness; the tectonic and flexural displacement stays with the grid.
- Examples: 87, a strike-slip offset of a drainage net (Wallace Creek,
  Sieh and Jahns 1984); 88, a flexural foredeep migrating ahead of a
  thrust belt (Flemings and Jordan 1989).

### Phase 7: waves and carbonates (optional)

Status: done. Both options are off unless asked for; runs without them
are unchanged.
- `[wave_fronts]` (with `[[wave]]`; `sedarch/processes/wave_fronts.py`):
  wave fronts by the Huygens principle as Tetzlaff (2005). Arrival times
  come by default from fast marching (Sethian 1996), or from Tetzlaff's
  shortest paths over 4, 8 or 16 neighbours (`neighbours`). The energy
  flux is carried along the crest normals in order of arrival, so it
  spreads behind gaps and around barriers. Waves shoal (linear theory),
  lose energy to bottom friction (Swart 1974, from `roughness`) and
  break at the Miche (1944) limit (`breaking`). The dissipated power
  replaces the energy map that the wave dispersion, the wave currents and
  the growth curves read; `WAVE_HEIGHT` is written each step. An optional
  onshore drift (`onshore_efficiency`; `wave_drift.py`) moves the classes
  that the waves lift above their Shields threshold (Soulsby and
  Whitehouse 1997). It has no published efficiency, so it is a
  sensitivity setting, off by default.
- `[[fuzzy_set]]` and `[[fuzzy_rule]]` (`sedarch/processes/fuzzy.py`):
  growth rates from fuzzy rules as Nordlund (1999). The inputs are water
  depth, wave energy, clastic rate and slope; AND is the minimum, "not"
  is the complement, conclusions are cut at the truth of their rule,
  combined by the maximum and read by the centroid. A `[[growth]]` group
  with rules takes its rate from them in place of its curves.

Benchmarks are in validation/wave_front_benchmarks.py (dispersion,
refraction against Snell, shoaling, friction decay, breaking, the gap,
the threshold and the drift budget) and validation/fuzzy_benchmarks.py
(membership, two rules worked by hand, "not", the light curve of
Bosscher and Schlager 1992 from three sets, and the growth step).
Examples: 90, a swell over a shoal and through a breakwater gap; 91, a
carbonate platform with fuzzy rules (light, waves and the mud of a
river; Schlager 2003).

### Phase 8: analysis to match the published workflows

Status: done. The measures extend `[sequence]` (`sedarch/model/sections.py`;
FILE_FORMATS.md section 4t, "Dip sections and points"):
- shoreline and shelf-edge trajectories along dip sections, with their
  classes (ARTC, DRTC, TTC, DTTC, STC; ascending, descending,
  transgressive, stationary). The shelf edge is the first steepening of
  more than `shelf_break_angle` basinward of the shoreline (default 0.025
  degrees, as Ding);
- dA and dS at the shoreline and at given points, and the stacking
  classes R, PA and APD from dA - dS (Ding et al. 2019, Sect. 4.2.2);
- the deposit and erosion along each section per step (Ding's sediment
  flux per unit width);
- Wheeler data (the water depth and the net sediment of each step at
  every sample). `check_examples.py` draws the diagram with Ding's
  water-depth windows.

Benchmarks are in validation/section_benchmarks.py. Example 89 has
shoreline classes as Ding et al. (Fig. 7) in 55 of 60 windows. The
ding2019_margin case measures CS1–CS5: its shoreline classes match in
49–56 of 60 windows and its shelf-edge classes in 27–32. The run's result
does not change with the measures.

## 4. Not planned

- A TIN or unstructured mesh: landformDynamics stays on SedArch's regular
  grid.
- Remeshing under horizontal motion: Phase 6 uses semi-Lagrangian
  advection instead.
- Running pyBadlands itself, or using its code. The module is written from
  the published equations.

## 5. Order and sizes

| Phase | Contents | Size | Depends on |
|---|---|---|---|
| 0 | framework | small | - |
| 1 | Ding needs | large | 0 |
| 2 | climate | medium | 1 |
| 3 | erosion laws | medium | 1 |
| 4 | slopes and gravity flows | medium | 1 |
| 5 | paleoenvironment and wind (a main process, `[paleoEnvironment]`; PALEOENVIRONMENT_ROADMAP.md) | large | - |
| 6 | flexure and horizontal motion | large | 0 |
| 7 | waves and carbonates | optional | 1 |
| 8 | analysis | medium | 1 |

Phases 2, 3, 4 and 8 are independent of each other once Phase 1 is done;
Phase 5 needs none of them.

## 6. References

- Ding, X., Salles, T., Flament, N., Rey, P. (2019). Quantitative
  stratigraphic analysis in a source-to-sink numerical framework.
  Geoscientific Model Development 12, 2571-2585.
- Helland-Hansen, W., Hampson, G.J. (2009). Trajectory analysis:
  concepts and applications. Basin Research 21, 454-483.
- Salles, T., Hardiman, L. (2016). Badlands: an open-source, flexible and
  parallel framework to study landscape dynamics. Computers & Geosciences
  91, 77-89.
- Salles, T., Ding, X., Brocard, G. (2018). pyBadlands: a framework to
  simulate sediment transport, landscape dynamics and basin stratigraphic
  evolution through space and time. PLoS ONE 13, e0195557.
- Braun, J., Willett, S.D. (2013). A very efficient O(n), implicit and
  parallel method to solve the stream power equation governing fluvial
  incision and landscape evolution. Geomorphology 180-181, 170-179.
- Sklar, L.S., Dietrich, W.E. (2004). A mechanistic model for river
  incision into bedrock by saltating bed load. Water Resources Research
  40, W06301.
- Whipple, K.X., Tucker, G.E. (2002). Implications of sediment-flux-dependent
  river incision models for landscape evolution. Journal of Geophysical
  Research 107(B2), 2039.
- Ferrier, K.L., Huppert, K.L., Perron, J.T. (2013). Climatic control of
  bedrock river incision. Nature 496, 206-209.
- Smith, R.B., Barstad, I. (2004). A linear theory of orographic
  precipitation. Journal of the Atmospheric Sciences 61, 1377-1391.

- Roering, J.J., Kirchner, J.W., Dietrich, W.E. (1999). Evidence for
  nonlinear, diffusive sediment transport on hillslopes and implications
  for landscape morphology. Water Resources Research 35, 853-870.
- Tetzlaff, D.M. (2005). Modelling coastal sedimentation through
  geologic time. Journal of Coastal Research 21, 610-617.
- Nordlund, U. (1999). FUZZIM: forward stratigraphic modeling made
  simple. Computers & Geosciences 25, 449-456.
- Sethian, J.A. (1996). A fast marching level set method for
  monotonically advancing fronts. Proceedings of the National Academy of
  Sciences USA 93, 1591-1595.
- Swart, D.H. (1974). Offshore sediment transport and equilibrium beach
  profiles. Delft Hydraulics Laboratory Publication 131.
- Miche, R. (1944). Mouvements ondulatoires de la mer en profondeur
  constante ou decroissante. Annales des Ponts et Chaussees 114.
- Soulsby, R.L., Whitehouse, R.J.S. (1997). Threshold of sediment motion
  in coastal environments. Pacific Coasts and Ports '97, 149-154.
- Bosscher, H., Schlager, W. (1992). Computer simulation of reef
  growth. Sedimentology 39, 503-512.
- Schlager, W. (2003). Benthic carbonate factories of the Phanerozoic.
  International Journal of Earth Sciences 92, 445-464.
- Mulder, T., Syvitski, J.P.M. (1995). Turbidity currents generated at
  river mouths during exceptional discharges to the world oceans. Journal
  of Geology 103, 285-299.
- Parsons, J.D., Bush, J.W.M., Syvitski, J.P.M. (2001). Hyperpycnal plume
  formation from riverine outflows with small sediment concentrations.
  Sedimentology 48, 465-478.
- Flemings, P.B., Jordan, T.E. (1989). A synthetic stratigraphic model of
  foreland basin development. Journal of Geophysical Research 94,
  3851-3866. doi:10.1029/JB094iB04p03851
- Sieh, K.E., Jahns, R.H. (1984). Holocene activity of the San Andreas
  fault at Wallace Creek, California. Geological Society of America
  Bulletin 95, 883-896.
- Staniforth, A., Côté, J. (1991). Semi-Lagrangian integration schemes for
  atmospheric models: a review. Monthly Weather Review 119, 2206-2223.
- Turcotte, D.L., Schubert, G. (2014). Geodynamics, 3rd edition.
  Cambridge University Press. doi:10.1017/CBO9780511843877
- van Wees, J.D., Cloetingh, S. (1994). A finite-difference technique to
  incorporate spatial variations in rigidity and planar faults into 3-D
  models for lithospheric flexure. Geophysical Journal International 117,
  179-195. doi:10.1111/j.1365-246X.1994.tb03311.x
- Watts, A.B., Zhong, S. (2000). Observations of flexure and the rheology
  of oceanic lithosphere. Geophysical Journal International 142, 855-875.
  doi:10.1046/j.1365-246x.2000.00189.x
