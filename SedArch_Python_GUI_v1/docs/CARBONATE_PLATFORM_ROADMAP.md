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
  like neighbours, falling to the maximum; the original code puts the
  optimum at (max - min)/2, which we take as a slip, the optimum is the
  user's); `profile = "bell"` (CarboCATLite's alternative depth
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
- Not yet (later phases): the steepest-descent transport of a fraction
  of production into transported facies (Burgess 2013, Sect. 2.4) and
  CarboCATLite's transport variants, siliciclastic input and carbonate
  concentration (C3 and after); facies statistics in the log
  (spatial entropy, Markov transition matrix, facies thickness against
  an exponential with the Kolmogorov-Smirnov test; C5).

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
  at 1 ka steps instead of 0.2 ka (output size), with their coast
  edges (mirrored in x, periodic in y; C4).
- Not done: CarboKitten's `intertidal_zone` shift of the breakdown and
  transport depth, its option of killing automaton cells that produce
  nothing, and the disintegration transfer function; steepest-descent
  transport of Burgess (2013, Sect. 2.4).

### C4: boundaries

Status: done.

- `edges = "closed" | "wrap" | "mirror"`, or one per axis
  (`["mirror", "wrap"]`, x then y: CarboKitten's coast, Fig. 8b), for
  the automaton and the active layer (which crosses only wrapped
  edges; a mirrored or closed edge passes no flux).
- Benchmark 19: a held corner node survives on like neighbours across
  a wrapped y edge and dies with it closed; loose sediment drifting to
  the corner crosses the wrapped edge only, nothing lost.

### C5: outputs and examples

- Per-node columns (age, depth, facies) and accumulation curves as CSV;
  dominant-facies Wheeler with `[sequence]`.
- Examples: ramp with three factories (94, done); our own atoll on a
  subsiding cone with a westward trade-wind drift (95, done); sea-level
  cycles (93, done); a Central Luconia-type pinnacle
  platform for validation (sea level of the published interpretation,
  constant subsidence, about 550–600 m of carbonate, five zones).

### C6: from the platform to seismic

- Textures from factories and transport (Dunham classes); compaction per
  texture; diagenesis rules from exposure time and burial
  (cementation, dissolution); inclusion-model rock physics and Gassmann
  fluid substitution; water, overburden and onlap fill around the body;
  convolution or point-spread imaging. Builds on `[synthetic]`.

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

Needed:
- Burgess, P.M. (2013). CarboCAT: a cellular automata model of
  heterogeneous carbonate strata. Computers & Geosciences 53, 129–140
  (C2, C3).
- Paola, C., Heller, P.L., Angevine, C.L. (1992). The large-scale dynamics
  of grain-size variation in alluvial basins, 1: theory. Basin Research
  4, 73–90 (C3, the active layer).
- Henglai et al. (2024), the Central Luconia platform (C5 validation).
- The rock-physics sources that CarboSeis uses (C6), once C5 is done.
