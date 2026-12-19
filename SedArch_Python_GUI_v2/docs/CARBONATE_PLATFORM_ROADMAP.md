# Carbonate platform: roadmap

`[carbonatePlatform]` is a main process (package
`sedarch/carbonatePlatform`, like `sedarch/paleoEnvironment`). It grows
carbonate factories by light, lets a cellular automaton decide which
factory occupies each node, and moves loose carbonate in an active layer
above the sea floor until it settles. Runs without the table do not
change; `[[growth]]` and `[paleoEnvironment]` stay as they are.

It is our own design, with plain-English keys. The published models below
are sources for the physics and for validation only.

## 1. Aims

Everything the published cellular-automaton carbonate models do, on
SedArch's grid and with its other processes:
- light-driven production per factory (euphotic, oligophotic, aphotic,
  pelagic), with insolation through time;
- spatial heterogeneity from a cellular automaton of producer occupancy
  (Burgess 2013);
- transport of loose carbonate in an active layer: disintegration of
  older sediment, down-slope flux, optional onshore wave drift, settling
  (lithification) with a half-life; the transported sediment of a factory
  kept as its own facies;
- side boundaries that wrap around or mirror;
- the outputs these models give: stratigraphic columns, age-depth models,
  sediment accumulation curves, dominant-facies Wheeler diagrams;
- from the result to synthetic seismic as the published workflow on top
  of them does: textures, texture compaction, diagenesis by exposure and
  burial, rock physics with fluid substitution, overburden and onlap fill.

## 2. What exists already

| Capability | In SedArch | Gap |
|---|---|---|
| Light production | `[[growth]]` `factory = "tropical"`: tanh(10 e^(−0.08 d)) (Bosscher and Schlager 1992) with fixed constants | per-factory maximum rate, extinction and saturation; insolation and its curve; pelagic production over the water column |
| Several factories | `[[growth]]` groups, factory presets, producer communities (`[paleoEnvironment]`), fuzzy rules | which factory occupies a node is never decided by its neighbours |
| Cellular automaton | none | the occupancy automaton of Burgess (2013) |
| Transport | diffusion (`[[dispersion]]`), waves, slope failure | active layer with disintegration, settling half-life, per-facies transport coefficient, depth-dependent onshore velocity; sediment buffer for the make-up of what disintegrates; transported facies |
| Boundaries | closed or open edges | wrap-around (periodic) and mirror (reflecting) |
| Subsidence, sea level, initial surface | `[[tectonics]]`, `[time]` curves, maps | none |
| Cementation | `[cementation]` | settling half-life is a different idea (immobilisation), kept apart |
| Wheeler diagram, sections | `[sequence]` (Phase 8 of the landform roadmap) | dominant-facies Wheeler; columns, age-depth and accumulation curves as CSV |
| Synthetic seismic | `[synthetic]`: matrix velocity, porosity-depth, Ricker convolution | textures, texture compaction, exposure and burial diagenesis, inclusion rock physics with Gassmann, overburden and onlap fill, point-spread imaging |

## 3. Phases

### C1: light production and insolation

Status: done (validation/carbonate_platform_benchmarks.py 1-5,
example 92).

- `[[carbonatePlatform.factory]]`: `sediment`, `max_rate` (m/ka),
  `extinction` (1/m), `saturation` (W/m²); production
  P = max_rate tanh(I e^(−k w) / I_k) under water, 0 above (Bosscher and
  Schlager 1992).
- `insolation` (W/m², default 400) and `insolation_curve` (time ka,
  W/m²).
- `pelagic = true`: production over the whole water column (the integral
  of P from the surface to the bed, per unit depth).
- The growth of each node is integrated over the step against the
  moving sea level (fourth-order Runge-Kutta, sub-steps of at most
  0.05 m of growth); the floor never grows above sea level.
- Benchmarks: the production curve against the equation; one column
  against the time from quadrature; under a rising sea the unstable
  balance depth w* (P(w*) = rise: keep up when shallower, drown when
  deeper); the pelagic integral; time-step independence.

### C2: cellular automaton

Status: done (benchmarks 6-7, example 92).

- Each node is held by at most one factory (`cellular = true`
  factories); a factory produces only where it holds the node.
- 5 × 5 neighbourhood; a held node stays while its count of the same
  factory is in `survive` (default 4 to 10); an empty node is taken when
  the count is in `colonise` (default 6 to 10); ties go round-robin.
- `cellular_every` steps (default 1), `random_seed`, random start;
  `edges` of the automaton "mirror" (default), "wrap" or "closed". As in
  Hidding et al. (2026) the automaton evolves by itself (no feedback from
  the water depth).
- Benchmarks: the rules on hand-made patterns (death, survival, birth,
  priority); 2000 moves on 50 x 50 wrapped: no die-out, no lasting
  pattern (memory fades to that of unrelated states in about 50 moves),
  equal shares.

### C2b: the options of CarboCAT and CarboCATLite

Status: done (benchmarks 8-14, example 93). CarboKitten (Julia) rebuilds
the core of CarboCAT (MATLAB): the same production law and automaton.
They differ in the options: the CarboCAT codes (Burgess 2013, the
original code and CarboCATLite) tie the automaton to the setting, and
CarboKitten adds the active layer (C3). Read for what they can do; no
code taken.

- Done, all off by default: per-factory `survive`, `colonise` and
  `reach` (square size); `max_depth` (a depth, or "light": where the
  light factor falls to 1e-6, as the CarboCAT codes), below which a
  factory can neither hold nor take a node; `on_exposure` "dormant"
  (Burgess 2013, Sect. 2.5: dry nodes keep their factory and grow again
  when flooded; they do not count as neighbours) or "empty" (as the
  CarboCATLite option); `neighbour_depth_limit` (neighbours weighed by
  depth difference, as CarboCATLite); `neighbour_production` (Burgess
  2013: production rising linearly from the minimum to the optimum of
  like neighbours, falling to the maximum; both CarboCAT codes put
  the optimum at min + (max - min)/2, ours is the user's); `profile = "bell"` (CarboCATLite's alternative depth
  curve); `production_curve` (a factor in time); per-factory
  `wave_energy` limits and `occupancy = "wave_energy"` (CarboCATLite's
  simple wave option: the factory of the nearest optimum) on the wave
  energy of [[wave]] instead of CarboCATLite's fetch index.
- Differences kept on purpose: an empty node goes to the first factory
  in priority that qualifies (Burgess 2013 and CarboKitten; the original
  code lets the last one win); the priority turns once per move (the
  paper; CarboCATLite turns it after every empty node).
- Example 93 is Model Run 2 of Burgess (2013) and is checked against
  its published numbers (end water depth, stratigraphic completeness,
  progradation/aggradation ratio, discontinuous exposure).
- Taken up later: the downslope transport of a fraction of production
  into transported facies (C7, CarboCATLite's steepest-slope rule) and
  the facies statistics in the log (C5); not taken: siliciclastic input
  and carbonate concentration.

### C3: active layer and transport

Status: done (`sedarch/carbonatePlatform/transport.py`; off by default,
`settling_half_life = 0`).

- Each step what the factories make and `breakdown_rate` (m/ka of the
  platform's sediment, taken from the top of the deposit under water,
  as CarboKitten's disintegration) go into the loose layer C of each
  factory; flux C (−d ∇η + v(w) n) with `slope_transport` d (m/ka per
  unit slope) and the wave drift v = `drift_speed` e^(−k w) tanh(k w)
  (`drift_decay` k; Hidding et al. 2026, eq. 14) in a fixed azimuth
  (`drift_direction`, as their atoll runs) or up the slope; C settles
  at ln 2 / `settling_half_life` as `transported_sediment` (default:
  the factory's own class).
- Numerics, our own: conservation form on the cell faces with
  first-order upwinding (CarboKitten upwinds the advective form of
  their eq. 7); sub-steps keep the Courant numbers of the flux and of
  the floor diffusion d C dt / dx² below 1/2 (their eqs. 11, 12) and
  are no longer than the half-life; within a sub-step the source and
  the settling are integrated exactly, so the result does not hang on
  the step length (CarboKitten adds the whole step's production and
  then settles 1 − 2^(−Δt/t½) once).
- Instead of their sediment buffer (FIFO rows of fixed thickness,
  Sect. 5.2) breakdown reads the layers of the column themselves, so
  there is no buffer resolution or depth limit and no facies mixing.
- Benchmarks 15–18 (`validation/carbonate_platform_benchmarks.py`):
  the equilibrium layer r t½ / ln 2 (eq. 9) exact; mass kept to
  1e-16; the floor diffusivity D = d C from the spreading of a mound
  within 1.3 % of d r t½ / ln 2, and 0.98, 0.99 and 1.06 of their
  Table 2 (r 5 and 10 m/Myr at 1000 yr, 5 m/Myr at 2500 yr). Their
  entries at larger r t½ fall below d r t½ / ln 2 (to 0.49 of it at
  50 m/Myr and 5000 yr); their pulse set-up is not given, so those
  were not rebuilt. The drift profile of their Fig. 14.
- Example 94: their baseline run (Fig. 5; the ALCAP example input),
  at 1 ka steps instead of 0.2 ka (output size), with edges mirrored
  in x and periodic in y, as their coast (C4; our mirror reflects about
  the edge node, as CarboCAT, theirs about the cell face).
- Not done: CarboKitten's `intertidal_zone` shift of the breakdown and
  transport depth, its option of killing automaton cells that produce
  nothing, and the disintegration transfer function. The downslope
  transport of the CarboCAT codes is C7.

### C4: boundaries

Status: done.

- `edges = "closed" | "wrap" | "mirror"`, or one per axis
  (`["mirror", "wrap"]`, x then y: mirrored and periodic, as
  CarboKitten's coast, Fig. 8b, but reflected about the edge node, as
  CarboCAT; CarboKitten reflects about the cell face), for
  the automaton and the active layer (which crosses only wrapped
  edges; a mirrored or closed edge passes no flux).
- Benchmark 19: a held corner node survives on like neighbours across
  a wrapped y edge and dies with it closed; loose sediment drifting to
  the corner crosses the wrapped edge only, nothing lost.

### C5: outputs and examples

Status: done.

- Done: `statistics = true` (Burgess 2013, Sect. 2.7): completeness,
  progradation/aggradation, transition probabilities with and without
  hiatuses, unit thicknesses against an exponential with the
  Kolmogorov-Smirnov test; the Markov and runs order metrics with
  their shuffle test (Burgess 2016; benchmark 23); `CARB_FACIES` per step (for Wheeler
  diagrams); `exposure_at = "end"` (dry nodes after the step's rise, the
  CarboCAT order). Benchmarks 21-22; example 96 = Model Run 1 (P/A
  0.2017 against 0.2026, completeness 0.53 against 0.55,
  non-exponential units, about 500 nodes per factory).
- Spatial entropy of the factory map (done; the definition the user
  supplied from Drummond and Dugan 1999 reproduces Burgess 2013, Model
  Run 1: 0.740 at the random start against about 0.7, time average 0.356
  against 0.36; benchmark 24).
- Central Luconia example (97, from Henglai et al. 2024). To do:
  per-node columns and accumulation curves as CSV.
- From Xi and Burgess (2022, Sedimentology 69, 1769-1788; in hand):
  the Markov order metric m and the runs order metric r with their
  Monte Carlo shuffles (done, from Burgess 2016); onshore cross-platform transport (straight, or
  refracted by Snell's law with the sensitivity F, their eqs 1-4) with
  an entrainment threshold (Warrlich et al. 2002, eq. 20); no in-place
  production in water under 1 m; rare supratidal deposition; implicit
  diffusion (K 20 000 m2/yr). Validation targets: their Tables 1 and 2
  (nine cases: spatial entropy, completeness, pm, pr; 100 x 30 cells of
  200 m, 2000 steps of 1 ka, subsidence 50 m/Myr).
  Sources read: Warrlich et al. (2002) eq. 20, tau_e = drho g D
  sin(alpha_c), with transport along the total shear stress until it
  falls below tau_d (= tau_e) and deposition L = L0 exp(-(S - Sd)/X),
  eq. 22; Burgess and Wright (2003) give fetch-scaled onshore transport
  (linear in fetch to 10 km and in water depth) and a regional direction
  that wanders by +-1 degree per step in a 160 degree range. Both, and
  Xi and Burgess, take the erosion and transport rules themselves from
  Burgess, Wright and Emery (2001, Basin Research 13, 1-16), and Xi and
  Burgess take the production modifier R from Masiero et al. (2020,
  Computers & Geosciences 138, 104453; R is our neighbour factor).
  Both read; onshore transport done (straight or refracted, entrainment
  threshold with an optional surface flow stress decaying with depth,
  Masiero et al. 2020; deposit depth drawn per step, Xi and Burgess
  Fig. 1C; benchmarks 25-27; peritidal statistics classes, tidal_range,
  benchmark 28; example 98).
- Examples: ramp with three factories (94, done); our own atoll on a
  subsiding cone with a westward trade-wind drift (95, done); sea-level
  cycles (93, done); constant eustasy with the statistics (96, done); a Central Luconia-type pinnacle
  platform for validation (sea level of the published interpretation,
  constant subsidence, about 550–600 m of carbonate, five zones).

### C6: from the platform to seismic

- Textures from factories and transport (Dunham classes); compaction per
  texture; diagenesis rules from exposure time and burial
  (cementation, dissolution); inclusion-model rock physics and Gassmann
  fluid substitution; water, overburden and onlap fill around the body;
  convolution or point-spread imaging. Builds on `[synthetic]`.
- Reference: the CarboSeis code (github.com/yupenglee2006-ui/CarboSeis,
  MIT; read for definitions and data, our own code): texture fractions by
  facies and depth class (shallow/mid/deep: its Table 2), compaction
  phi0 and c per texture, mineral and fluid moduli and the pore aspect
  ratios (inter 0.15, stiff 0.8, crack 0.02) and pore-type shares per
  texture (Tables 3-4), diagenesis rules (meteoric exposure over 0.02
  Myr: -0.06 mouldic, -0.08 cement; burial cementation; optional
  dolomite and leaching); rock physics: Voigt-Reuss-Hill matrix, dry
  pores by differential effective medium with Berryman (1980) P and Q,
  Gassmann; Level 1 convolution in time and Level 2 point-spread
  imaging in depth (dip limit, Lecomte et al. 2015). Validation targets:
  its base case by zone (tables/base_case.csv: interior compacted 402 m,
  porosity 0.27 before and 0.21 after diagenesis, Vp 4356 m/s, density
  2.36, top reflection +0.24, margin dip 22.6 deg) and its verification
  tests (Table A1: wedge tuning at lambda/4, PSF amplitude 0.01 of flat
  at 60 deg, sphere-limit of the inclusion model).

Status: done (`sedarch/carbonatePlatform/seismic.py`,
`[carbonatePlatform.seismic]`, off by default; benchmarks 29-34: the
preserved layers, compaction with the solid kept, exposure, the
inclusion model against the sphere and dilute limits, the
Hashin-Shtrikman bound and Gassmann, wedge tuning 29 m against their
30 m, the point spread 0.013 of flat at 60 deg against their 0.01;
example 99, the Luconia platform of example 97 taken to seismic and
compared zone by zone with their base case). Our choices, stated where
they are used: the zones are the geometric ones of their analysis code,
with a basin zone of our own (top within 50 m of the deepest); 200 m of
basement under the platform; spikes on a 0.1 ms grid before the
resampling; the transported oligophotic facies is not kept apart (it
settles as its factory); exposure counts from a layer's own step.

### C7: downslope transport

Status: done (`downslope_transport`, off by default;
`transport.steepest`; benchmarks 35-37; example 100).

- The steepest-slope transport of CarboCATLite (Apache-2.0, read for
  its definitions): a share of what each held node makes flows to the
  lowest neighbour, goes on down slopes over a gradient or by chance,
  lays half of itself where the slope is gentle and fills hollows up to
  sea level.
- The rule of Burgess (2013, Sect. 2.4), an equal split among all lower
  free neighbours, is not built: its code was never published (the 2012
  CarboCAT upload calls no transport) and the later CarboCAT codes
  replaced it with the steepest-slope flows.
- Checked against CarboCATLite itself (run in GNU Octave 11.3 for the
  comparison only): on its own state of Model Run 3 at step 51, its
  transport and ours, 10 seeds each, lay 87.7 +- 0.4 and 87.8 +- 0.4 m
  of the 94.8 m moved, reach 0.768 and 0.765 of the nodes, lay 0.160 /
  0.580 / 0.260 and 0.164 / 0.575 / 0.261 of it in water under 0.05,
  0.05-0.2 and 0.2-0.5 m, and their mean deposit maps correlate at
  0.95. Whole runs are not compared: CarboCATLite's automaton (an
  empty node takes the factory that would produce most) leaves only
  the euphotic factory by step 170, ours keeps the rules of Burgess
  (2013) that example 96 matches.
- Example 100 is Model Run 3 of Burgess (2013) (example 96 with 0.75 and
  0.25 of the euphotic and oligophotic production carried) with the
  gradients and the chance to carry on of CarboCATLite's parameter
  file: carried facies 0.27 of the map against his 10 %,
  progradation/aggradation 0.90 against his 0.57 (0.20 without
  transport); no number tuned. His runs used the 2013 rule, which
  carries less.
- CarboCATLite multiplies its gradient by the cell side in km and
  compares the result with the drop to the lowest neighbour (m) when a
  flow starts and with the slope (m/m) on the way; the two are the keys
  `start_drop` and `transport_gradient`, which take the same number to
  follow it.
  The depth dependence of the carried share under its wave routine is
  not taken (C8).

### C8: the rest of the CarboCAT codes (last phase)

Status: built (item 1: `cross_platform_transport`, example 101,
benchmarks 38–42; item 2 dropped; item 3: `platform_trajectory` with our
own backstepping distance, `covered_nodes`, example 102 (our own
backstepping case), benchmarks 43–45; item 4: `reworked_above_sea`,
`abandon_below`, `breaks_down_to`, `breaks_down_share`, example 103 (our
own reef and rubble ramp), benchmarks 46–48; item 5: `clastic_tolerance`
on SedArch's own clastic processes, `supply_mixing` (a steady,
mass-conserving supply budget), soil by alteration in place, example 104
(our own mixed shelf lagoon), benchmarks 49–51). The roadmap ends with
this phase.

1. Cross-platform transport, as the 2025 CarboCAT and Masiero et al.
   (2020) do it (the latest form; CarboCATLite's current-direction rule
   is not taken): entrainment where the shear stress of a current
   (largest at the surface, falling with depth) plus that of the slope
   beats the critical stress of the grains; fine grains carried in
   suspension along the current and laid in still water, coarse grains
   carried as bedload along the total stress until it falls below the
   critical stress; where the slope stress wins, the load goes to
   gravity flows built after Lobyte3D (Burgess et al. 2019).
2. Not taken: CarboCATLite's `calculateTransportFraction` ramps the
   share carried with water depth only (a fixed 60 m base, a jump at
   its minimum depth), and the 2025 CarboCAT dropped it for a fixed
   share per factory, which the factory `transport_fraction` already is.
3. Platform-top trajectory, as Wang, Burgess and Rankey (2026) and the
   2025 CarboCAT analysis do it (the latest form): the platform top of
   each step (water shallower than where the deepest factory makes a
   threshold rate), its connected areas, the area and centroid of the
   largest, as CSV, and the backstepping time, distance and metric Mb in
   the log. CarboCATLite's `calculatePlatformMarginTrajectory` (the
   margin along one dip line) is not taken: Lite only calls it in a line
   that is commented out, and the 2025 analysis replaces it.
4. CarboKitten's smaller options: the intertidal zone that shifts the
   breakdown and transport depth, the removal of automaton cells that
   produce nothing, and the disintegration transfer function.
5. Siliciclastic input, carbonate concentration in the water and soil
   on exposed tops (CarboCATLite), on SedArch's own siliciclastic
   processes where they exist.

### C9: calibration, real rock, coupling and CarboKitten's solver

Asked for on 14 December 2026, after C8. Four parts; each new option off by
default, existing results byte-identical, a new example for each.

1. **Calibration of our own choices against measurements.** Each value is
   set from a published measurement, with its range, and its effect shown
   by a sensitivity run (not tuned to a model result):
   - `supply_mixing`, `supply_yield`: residence time and carbonate
     drawdown of water on a platform top (Great Bahama Bank, Florida Bay);
     the decay length sqrt(e K w / P) checked against measured
     saturation or alkalinity gradients from the margin inward;
   - `clastic_tolerance`: sedimentation and turbidity thresholds of
     corals and other producers (Rogers 1990; Fabricius 2005; Woolfe and
     Larcombe 1999), converted from mg cm-2 d-1 to m/ka with the
     density and porosity of the mud;
   - `soil_rate`, `soil_depth`: rates and depths of calcrete and
     terra-rossa formation on exposed carbonate;
   - `abandon_below`: the growth potential below which platforms drown
     (Schlager 1981), set per factory from the measured rates.
   Output: a table of each key, the measurement, its source and range, in
   FILE_FORMATS.md and the example notes; benchmark entries for the unit
   conversions.

   Status of part 1 (built 14 December 2026): the table is in
   FILE_FORMATS.md section 4z2 and in the key comments; benchmark 55
   recomputes every conversion. `supply_yield` now defaults to the
   measured 5.4e-5 (largest CaCO3 loss of Bahama Bank water; 3.5e-5 from
   the mean rate and half-time); no existing example used the old
   default (104 sets 1.5e-5), so all results stay byte-identical.
   `supply_mixing` 166-277 m2/s from the water ages (104-415 for the
   ages x 2 or / 2); `soil_rate` 0.001-0.004 m/ka and `soil_depth` 0.5-2 m
   (Machette 1985); `abandon_below` 0.01-0.1 m/ka (Schlager 1981).
   `clastic_tolerance` has no measured net value: the coral limits
   (Rogers 1990, Fabricius 2005) are gross trap rates; Woolfe and
   Larcombe (1999) were not used. Example 107 (Bahama Bank west of
   Andros, measured inputs only, three variants) lays 1.62 m of mud in
   5 ka against the measured 1.5 m (1.19-2.13 m in the variants).
2. **Test against real rock.** One platform with published wells or
   cores and seismic, run with measured inputs only (sea level,
   subsidence, the C9.1 values), and its thickness, facies succession,
   porosity and geometry compared with the data, misfit stated. First
   choice: Central Luconia (example 97 set-up; wells and seismic in
   Zampetti et al. 2003, 2004 and Kosa et al. 2015, already in hand).
   A second, outcrop case (geometry of clinoforms and facies belts) if
   the papers can be had.

   Status of part 2 (built 14 December 2026): example 108, the platform
   of example 97 (Henglai et al. 2024) with Kosa et al.'s (2015)
   Central Luconia production (450 m/My from 0 to 5 m, e-folding 12 m),
   200 m/My of subsidence and 5 m/My of background mud, and the Morley et
   al. (2021) sea level; variants with the Haq (1987) eustasy, no
   eustasy and a 15 m production scale. Fits: 680 m at the centre
   against at least 650 m in well D; tops within 20 m of sea level; 11
   exposures at the Morley falls. Misses: no backstepping and no
   drowning by 12 Ma (production outpaces subsidence plus the rises;
   Henglai's higher local subsidence is not measured), relief 676 m
   against about 450 m (Zampetti's platform, a different one), flanks
   as walls (no transport). The Haq eustasy drowns the platform at
   14.86 Ma with 74 m laid, so it is inconsistent with the wells.
   Porosity not modelled. Zampetti et al. 2003 (Geol. Soc. Malaysia
   Bull. 47, 139-152) not in hand; Warrlich et al. 2002 unreadable as
   text.

   Fit to the observations (16 December 2026, onsets refitted 19 December
   with 2.5 ka steps and no thinning of the mud): example 109. Targets are
   observations only (wells, cores, seismic), not published
   interpretations; one value is tuned, the onset of the clay rise.
   With the observed Base Carbonate start, slope failure and a late
   subsidence pulse (12.5 Ma), the onset 12.34 Ma gives 7 of 8 fitted
   measures and 1 of 1 held out (last exposure); of three measures of
   another platform (Zampetti et al. 2003, 2004), reported apart, it
   meets the flank dips only. Without
   the clay rise the pulse alone drowns the platform at 12.21 Ma but
   leaves no argillaceous top. A normal fault beside the well (100 m
   throw, steady slip; no throw measured) in place of the pulse, with
   the onset refitted to 12.69 Ma, also gives 7 of 8 and 1 of 1 and
   sheds carbonate 1.4 km (variant `fault_for_pulse`; 25-50 m of throw
   does not drown the platform). Turbid water or nutrients (the
   `[paleoEnvironment]` producers) cannot replace the tuned onset: the
   clay laid implies at most about 0.4 mg/L of suspended sediment, far
   below coral stress levels, and the steady water fields have no time
   of their own. Since 17 December 2026 a factory can respond to those
   fields (`suspended_sediment_response`, `temperature_response`,
   `salinity_response`, `nutrient_response`; example 111, benchmark 56),
   but for Luconia no dated clay source, turbidity or nutrient value
   exists (Vahrenkamp 1998 gives only the gap between the top of the
   carbonate and the base of the clastics, 0-6 My by platform), so the
   onset stays the one tuned value. One comparison on the same inputs and a scorecard fixed
   beforehand: CarboKitten v0.8.0 and CarboCATLite v1.0.1 as released
   score 0 of 8 at both levels (no tuning; one tuned onset). Still
   missed by every model: the platform area (8 against about 30 km2),
   the 1.5 km slides and the low early relief.
3. **Coupling demonstration.** One platform on a tilting fault block
   with SedArch's compaction, fault motion and flexural isostasy, run
   with each coupling on and off, showing how each feeds back on the
   platform (water depth, factory mosaic, drowning or keep-up, shedding).
   No new physics; the result is the difference between the runs.

   Status of part 3 (built 14 December 2026): example 106, the factories
   of example 94 on a floor cut by a normal fault (0.3 m/ka, elastic
   half-space), chalk compaction and flexure (elastic thickness 3 km),
   and four variants (no fault, no compaction, no flexure, none).
   The fault decides the platform: the hanging wall drowns (132 m of
   water at the end) while the footwall keeps up and its crest rises
   10.7 m above sea level; flexure adds 5-7.5 m of subsidence (hanging
   wall 8 m deeper, crest 5 m lower); compaction is the smallest
   coupling (horizons lowered at most 2.15 m). make_examples writes the
   variants (`variants/<name>.toml`, tables left out or values changed)
   and run_examples runs them.
4. **CarboKitten's transport solver and its v0.7-0.8 additions** (read
   for their rules only; Apache-2.0, nothing copied):
   - an RK4 integrator of the active layer and a fixed sub-step count, as
     options beside our sub-step integration, with a benchmark that
     compares all three against the analytical cases of C3;
   - depth-interpolated production (a factor at depth knots, linear
     between) and production multiplied inside time windows, per factory;
   - the active layer counted in the water depth (their issue 153);
   - the wave fields: more than one onshore direction and strength;
   - checked as already present in SedArch, to be confirmed: time- and
     space-variable subsidence, erosion on exposure without the automaton,
     a mass-conserving physical erosion (no sediment buffer).

   Status of part 4 (built 14 December 2026): `transport_solver` ("exact",
   "euler", "rk4") and `transport_substeps` (benchmark 52: orders 1.06 and
   4.09, mass to 3e-16); `profile = "table"` with `depth_table`, and a
   `production_curve` per factory (benchmark 53); `loose_in_depth`;
   `drift_fields` (benchmark 54); example 105_solver_wave_ramp uses all of
   them. Already present and not rebuilt: subsidence varying in time and
   space (`[[tectonics]]` maps and curves, faults, thermal subsidence),
   erosion of exposed rock without the automaton (hillslope, karst,
   rivers) and a closed mass budget (no sediment buffer).

## 4. Papers

In hand:
- Hidding, J., et al. (2026). CarboKitten.jl – an open source toolkit for
  carbonate stratigraphic modeling. Geoscientific Model Development 19,
  6207–6229.
- Li, Y., AlKawai, W.H. (2026). CarboSeis v0.1: a workflow for
  constructing seismic models of carbonate platforms from CarboKitten
  forward simulations. EGUsphere preprint, 10.5194/egusphere-2026-6612.
- Bosscher, H., Schlager, W. (1992). Computer simulation of reef growth.
  Sedimentology 39, 503–512 (equation as given by Hidding et al.).

Also in hand: Burgess, P.M. (2013). CarboCAT: a cellular automata model
of heterogeneous carbonate strata. Computers & Geosciences 53, 129–140
(C2, C3); Paola, C., Heller, P.L., Angevine, C.L. (1992). The large-scale
dynamics of grain-size variation in alluvial basins, 1: theory. Basin
Research 4, 73–90 (C3, the active layer).

Also in hand for C8: Burgess, P.M., Masiero, I., Toby, S.C., Duller,
R.A. (2019). A big fan of signals? Exploring autogenic and allogenic
process and product in a numerical stratigraphic forward model of
submarine-fan development. Journal of Sedimentary Research 89(1), 1–12,
doi:10.2110/jsr.2019.3 (Lobyte3D); Wang, Y.-J., Burgess, P.M., Rankey,
E. (2026). Process and palaeoclimate significance of carbonate platform
drowning geometries. Communications Earth & Environment 7, 516,
doi:10.1038/s43247-026-03503-1 (platform-top trajectory); the 2025
CarboCAT code (Apache-2.0, read for its rules only).

Needed:
- None for C5 or C6: Henglai et al. (2024), Burgess (2016), Xi and
  Burgess (2022), Warrlich et al. (2002), Burgess and Wright (2003),
  Burgess et al. (2001), Masiero et al. (2020) and the C6 sources (Xu
  and Payne 2009, Berryman 1980, Anselmetti and Eberli 1993, Lecomte et
  al. 2015, Xu and White 1995, Eberli et al. 2003, Gassmann 1951,
  Batzle and Wang 1992, Athy 1930, Zampetti et al. 2003 and 2004, Kosa
  et al. 2015) are in hand.
