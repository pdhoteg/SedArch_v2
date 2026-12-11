# Paleoenvironment: roadmap

`[paleoEnvironment]` is a main process (package `sedarch/paleoEnvironment`,
like `sedarch/highEnergyEvents`). It works out the environment of every
node in every step. Producer communities grow from that environment, and
the wind moves sand and dust on dry ground. The process works with or
without `[landformDynamics]`. Runs without the table do not change, and
`[[growth]]` stays as it is.

It is our own design. Its keys are plain English, never another program's
parameter names or input formats. The published models below are sources
for the physics and for validation only.

## 1. Aims

- Environmental fields on the grid in every step:
  - water depth and slope;
  - wave and current energy;
  - suspended sediment (turbidity);
  - light at the bed;
  - temperature, salinity, nutrients and oxygen.
- Carbonate producer associations, for example:
  - ramp association: molluscs, red algae, bryozoans;
  - reef association: hermatypic corals;
  - seagrass;
  - microbial mounds;
  - cool-water heterozoans.
- How the associations grow:
  - each grows logistically towards a carrying capacity set by its
    environmental suitability;
  - each helps or hinders the others through an interaction (community)
    matrix;
  - suspended clastics and lime mud harm them.
- Production per association, laid down as its own sediment and facies:
  - mixed carbonate–clastic systems, where river mud can shut a reef
    down;
  - lime mud produced and exported.
- Wind on dry ground:
  - saltation above a threshold wind;
  - sand sheets and dunes;
  - dust and loess.
- A map of the depositional environment for every step (alluvial,
  aeolian, lagoon, shoreface, reef, ramp, slope, basin), for the facies
  tools and the wells.

## 2. What exists already

| Need | Exists in SedArch | Phase 5 adds |
|---|---|---|
| depth, sea level | every step | - |
| wave energy | `[[wave]]` (`WAVE_ERG_MAP`) | a wave and current energy field at the bed (orbital speed with depth) |
| turbidity | `[[growth]]` `clarity_curve` (`TURBIDITY_MAP`, deposition rate as a proxy) | suspended concentration per class from advection and diffusion with settling |
| carbonate growth | `[[growth]]`: rate × curves of depth, energy, turbidity; factory presets | population dynamics with interactions and poisoning |
| light | depth curves only | light at the bed (Beer–Lambert, attenuation from water and turbidity) |
| temperature, salinity, nutrients | none | fields from curves, restriction and river input |
| wind | orographic rain only | saltation, dunes, loess |

## 3. Phases

### 5a: environment fields

**Status: done** (sedarch/paleoEnvironment/fields.py and process.py;
FILE_FORMATS.md section 4x; example 79; validation/environment_benchmarks.py
5-10). As built:
- the flow is steady per step, from explicit inflows (x, y) to the named
  open edges, with a minimum depth for flow (Bitzer and Salas 2002);
- salinity and nutrients are tracers with river and open-sea values,
  evaporation and uptake (no restriction index or upwelling term);
- oxygen is the `[organic]` oxygen of the step before;
- the light coefficients have no defaults: they must be given;
- the producers read every field through their trapezoids and are harmed
  by the suspended load of each sediment; lime mud can be carried.

The plan as written before the work:

- **Depth-averaged flow.** A steady flow driven by river inflows, open
  boundaries and wave-driven currents, as a potential (irrotational,
  inviscid, depth-uniform) flow: div(T grad h) = q, solved on the grid
  (Bitzer and Salas 2002; Gratacós et al. 2009, eq. 1). The tidal
  `[tides]` and wave currents add to it.
- **Suspended sediment.** For each clastic class:
  - advection, diffusion and dispersion in the water column
    (Gratacós et al. 2009, eq. 2), with dispersion = dispersivity × speed;
  - deposition dC_d/dt = f_d C (their eq. 3), with f_d from the settling
    velocity and the depth, falling to zero as the flow speed reaches the
    critical speed for deposition (Hjulström 1935; their Fig. 3).
- **Light at the bed.** I = I0 exp(−(k_w + k_s C) d): k_w for clear water,
  k_s for suspended sediment (sources to be checked: Kirk 2011; Bosscher
  and Schlager 1992 for the light-saturation curve already used).
- **Temperature, salinity, nutrients, oxygen:**
  - temperature from a surface curve through time and a fall with depth;
  - salinity from evaporation against exchange with the open sea (a
    restriction index from the distance and the depth of the path to
    open water);
  - nutrients from rivers (with the suspended load) and upwelling at the
    shelf edge;
  - oxygen from mixing (wave energy) and depth.
  These are simple, documented fields, each with its own curves, never
  tuned.
- **Output maps:**
  - `ENV_FLOW_SPEED`, `ENV_SUSPENDED`, `ENV_LIGHT`, `ENV_ENERGY`;
  - `ENV_TEMPERATURE`, `ENV_SALINITY`, `ENV_NUTRIENTS`, `ENV_OXYGEN`.

### 5b: producer communities

**Status: done** (sedarch/paleoEnvironment: settings.py, producers.py,
process.py; FILE_FORMATS.md section 4w; example 78;
validation/environment_benchmarks.py). Factors: depth, slope, wave
energy and the clastic input of the step, and with 5a the light,
temperature, salinity, nutrients, suspended load, flow speed and
oxygen; lime mud is laid where it is made unless 5a carries it.

- For each association i (a `[[paleoEnvironment.producer]]`), the
  population x_i (0–1 of the carrying capacity) follows the generalized
  Lotka–Volterra equations (Clavera-Gispert et al. 2017, eqs. 1–3):
  dx_i/dt = ε_i x_i + Σ_j a_ij x_i x_j, with a_ii = −ε_i/K_i (logistic
  growth), and losses to suspended sediment and lime mud
  (Bitzer and Salas 2002, eqs. 4–6; Gratacós et al. 2009, eq. 4):
  − g_i x_i M − Σ_k h_ik x_i C_k.
  - ε_i = ε_max,i f_env (Clavera-Gispert et al. 2017, eq. 6). Each factor
    (depth, slope, flow speed, nutrients, each suspended class) is a
    trapezoid: 0 below A and above D, 1 between B and C, linear between
    (their Fig. 4). The factors combine by the minimum (eq. 4) or the
    product (eq. 5). The older depth-only growth
    a(z) = a_max (z_max − z)/z_max (Bitzer and Salas 2002, eq. 3) is the
    special case A = 0, B = 0, C = 0, D = z_max with a linear fall.
  - a_ij is the community matrix, −1 to 1 (Clavera-Gispert et al. 2017,
    Table 1: competition, mutualism, predation and so on).
  - Above a critical suspended concentration a population drops to its
    seed value, so it can return later (Gratacós thesis, section 3.5;
    Bitzer and Salas 2002, Table 2).
- Production: dP/dt = R_max,i x_i/K_i (Clavera-Gispert et al. 2017,
  eq. 7; Bitzer and Salas 2002, eq. 7). Lime mud
  dM/dt = Σ d_i x_i/K_i (eq. 8), and a part of both goes into the
  suspended load (eq. 9) and settles with the clastics:
  deposition rate (s_v/depth) C, s_v = s_0 (v_c − v)/v_c, zero above
  v_c (Bitzer and Salas 2002, eqs. 14–16).
- Published parameter sets for the examples and benchmarks:
  - Mola de Xert, three associations (Bitzer and Salas 2002, Table 2);
  - Vallès-Penedès, ramp and reef associations with four clastic classes
    (Gratacós et al. 2009, Table 1);
  - ramp with corals, benthic foraminifera, rhodoliths and planktonic
    foraminifera: trapezoids and community matrix (Clavera-Gispert et al.
    2017, Tables 3 and 4).
- Implicit or sub-stepped solution: the equations are stiff, with time
  steps of days in the published model (Gratacós et al. 2009).
- **Output maps:**
  - `PRODUCER_<name>`: the population;
  - `ENV_SUITABILITY_<name>`;
  - `PRODUCTION_<name>`.
- **Benchmarks:**
  - logistic growth to E_i;
  - the two-species competition and predator–prey cases against their
    closed forms and fixed points;
  - mass of the produced sediment against the integral of production.

### 5c: wind-blown sediment (aeolian)

**Status: done** (sedarch/paleoEnvironment/aeolian.py, a process of its
own after paleoEnvironment; FILE_FORMATS.md section 4y; example 80;
validation/aeolian_benchmarks.py). As built:
- winds are uniform over the grid (no `map`), each with a share of the
  time and an optional `speed_curve`; the log gives the drift potential
  of each wind and the resultant (Fryberger and Dean 1979);
- flux laws of Durán et al. (2011) and Kawamura (1951); no Owen law (it
  needs a settling law for sand);
- no slope or topographic speed-up of the wind and no vegetation cover
  as such (`roughness_density` stands for roughness elements);
- sand is laid in water up to the water surface; ground is lifted down
  to `water_table_height`; a loose basement leaves the classes the wind
  does not take as a lag;
- dust settles only where no sand saltates (on water, on ground stripped
  of sand, beyond the sand), in the flux mode only; over the sea it is
  laid at once rather than through the pelagic rain;
- the slab model works on the grid axis nearest the wind, with the
  repose step rounded to whole slabs.

- **Wind** (`[paleoEnvironment.wind]`):
  - speed at a reference height and direction, through time
    (`speed_curve`, for example stronger glacial winds) and over the grid
    (`map`);
  - u* from the logarithmic law of the wall, with z0 = k_s/30 and k_s from
    the grain size (Kok et al. 2012, eqs. 2.18 and 2.21).
- **Threshold:**
  - the fluid threshold of Shao and Lu (2000),
    u*ft = A_N √(ρ_p g D/ρ_a + γ/(ρ_a D)), A_N = 0.111 and
    γ = 1.65–5.00 × 10⁻⁴ N/m (Kok et al. 2012, eq. 2.8);
  - the impact threshold at 0.8 of it for Earth (Bagnold 1941);
  - raised by soil moisture (Fécan et al. 1999) and by vegetation cover
    (Raupach et al. 1993). Moisture: u*wt/u*ft = 1 below w′ and
    √(1 + 1.21 (w − w′)^0.68) above, w′ = 0.0014 clay² + 0.17 clay, with w
    the gravimetric moisture and clay in % (Fécan et al. 1999).
- **Saltation flux** (Kok et al. 2012, Table 1):
  - Kawamura (1951), Q = C_K ρ_a/g u*³ (1 − u*t²/u*²)(1 + u*t/u*) with
    C_K = 2.78 (2.61, White 1979);
  - or Durán et al. (2011), Q = C ρ_a/g u*t u*² (1 − u*t²/u*²) with
    C ≈ 5, the form the review supports;
  - or Owen (1964), Q = c_s ρ_a/g u*³ (1 − u*t²/u*²),
    c_s = 0.25 + w_s/(3u*), as used in a stratigraphic model by Salles et
    al. (2011).
  The flux saturates over 1–20 m (Kok et al. 2012, section 2.2), less
  than a cell, so cells carry the saturated flux. Only loose deposits on
  dry ground move (limited by supply).
- **Sand sheets and dunes:**
  - the Exner equation on the flux divergence (upwind);
  - deposition where the flux falls (weaker wind, wet or vegetated
    ground, upslope);
  - lee slopes above 34° avalanche into slip faces;
  - on grids of metres, dunes grow with an optional slab model
    (Werner 1995: slabs picked at random, moved l = 5 cells downwind and
    laid with probability 0.6 on sand and 0.4 on bare ground, a 15°
    shadow zone in the lee, a 30° angle of repose; slab height 1/3 of
    the cell);
  - on coarse grids a dune field is a sand body as large as the cells,
    with its dune type from the wind regime (drift potential, Fryberger
    and Dean 1979).
- **Dust and loess:**
  - vertical dust flux F = α Q (Marticorena and Bergametti 1995;
    α 10⁻⁵–10⁻² 1/m), from the silt and clay of the soil;
  - carried downwind and laid down with a deposition that falls off with
    distance, building a loess blanket; dust is trapped mainly where
    vegetation is dense or the wind slows against relief, with sand
    sheets and dunes next to the source and loess further on (Pye 1995,
    Fig. 11); mean travel of coarse and medium silt a few tens to a few
    hundreds of km in storms (Pye 1995). Each silt or clay class travels
    a mean distance L = U t, with suspension time t = 2ε/w_s² (Tsoar and
    Pye 1987, eqs. 7–8; ε the turbulent exchange coefficient, 10⁴–10⁷
    cm²/s, w_s the settling velocity): for U = 15 m/s and ε = 1 m²/s a
    20 µm grain goes about 30 km, as in their Fig. 3. Dust falls off
    downwind as exp(−x/L) per class; long-term
    accretion below about 0.3 mm/a even where loess exceeds 200 m
    (Pye 1995);
  - dust over the sea joins the pelagic rain.
- **Output:**
  - maps `AEOLIAN_FLUX`, `AEOLIAN_EROSION`, `AEOLIAN_DEPOSITION`;
  - a budget row `aeolian`.
- **Benchmarks:**
  - thresholds against Shao and Lu (2000);
  - flux against the u* curves (Kok et al. 2012, Fig. 18);
  - mass balance on a closed grid;
  - loess thinning against the decay law.

### 5d: depositional environment and examples

- `ENV_CLASS` for every step, from the fields (alluvial, aeolian dune,
  sand sheet, loess, lagoon, shoreface, reef, ramp, slope, basin). It is
  also written to the facies tools and the wells.
- **Examples:**
  1. a mixed carbonate–clastic half-graben: reef and ramp associations
     shut down by a prograding fan delta, with a twin run without the
     clastic input (after Gratacós et al. 2009);
  2. a carbonate ramp with interacting associations (after
     Clavera-Gispert et al. 2017);
  3. a coastal dune field fed by a beach;
  4. a desert sand sea with sand sheets;
  5. a loess blanket downwind of an outwash plain.
- **Validation:** ramp zonation and the clastic shutdown against the
  published cases. Only published physics and observed ranges are used;
  tuning is kept for sensitivity runs.
- **Status: done.** `sedarch/paleoEnvironment/classes.py`
  (`[paleoEnvironment.classes]`, 14 classes), `[[facies]]`
  `environments`, the `ENV_CLASS` well curve, `critical_fetch` for
  beach supply (Bauer and Davidson-Arnott 2003), examples 81-86 and
  `validation/class_benchmarks.py`.
  - Wave bases: given depths, periods (one third of the deep-water
    wavelength) or the effective bases of Immenhauser (2009, Table 1).
    Wave size has a single mode through time (Peters and Loss 2012), so
    the two bases are two depths of one probability, not two processes.
  - Clastic shutdown (81 against 82): within 5 km of the mouths reef
    0.24 against 0.93 of the node-steps, carbonate 31 % against 100 %.
  - Ramp zonation (83): mid ramp 13-30 m, outer ramp from 30 m at the
    first step, on the 8 and 30 m bases; corals in reef, rudists in the
    inner ramp, orbitolines in the mid ramp and on the slope.
  - Clavera-Gispert et al. (2017) give the habitat trapezoids and the
    facies rules but no production rates, so example 83 keeps the
    published Mola de Xert communities (Bitzer and Salas 2001) and uses
    their 40 % share rules for the facies.

## 4. Papers

Have (read):
- Bitzer, K., Salas, R. (2002). SIMSAFADIM: three-dimensional simulation
  of stratigraphic architecture and facies distribution modeling of
  carbonate sediments. Computers & Geosciences 28, 1177-1192.
- Gratacós, O. (thesis, English translation). SIMSAFADIM-CLASTIC: 3D
  modelling of underwater clastic transport and sedimentation and
  carbonate production. Universitat de Barcelona.
- Gratacós, O., Bitzer, K., Cabrera, L., Roca, E. (2009). SIMSAFADIM-CLASTIC:
  a new approach to mathematical 3D forward simulation modelling for
  terrigenous and carbonate marine sedimentation. Geologica Acta 7,
  311-322.
- Clavera-Gispert, R., Gratacós, O., Carmona, A., Tolosana-Delgado, R.
  (2017). Process-based forward numerical ecological modeling for
  carbonate sedimentary basins. Computational Geosciences 21, 373-391.
- Kok, J.F., Parteli, E.J.R., Michaels, T.I., Karam, D.B. (2012). The
  physics of wind-blown sand and dust. Reports on Progress in Physics 75,
  106901.
- Fécan, F., Marticorena, B., Bergametti, G. (1999). Parametrization of
  the increase of the aeolian erosion threshold wind friction velocity
  due to soil moisture for arid and semi-arid areas. Annales Geophysicae
  17, 149-157.
- Werner, B.T. (1995). Eolian dunes: computer simulations and attractor
  interpretation. Geology 23, 1107-1110.
- Pye, K. (1995). The nature, origin and accumulation of loess.
  Quaternary Science Reviews 14, 653-667.
- Salles, T., Griffiths, C., Dyt, C. (2011). Aeolian sediment transport
  integration in general stratigraphic forward modeling. Journal of
  Geological Research 2011, 186062.

Cited through the papers above (forms checked there):
- Shao, Y., Lu, H. (2000). Journal of Geophysical Research 105(D17),
  22437-22443 (through Kok et al. 2012, eq. 2.8).
- Marticorena, B., Bergametti, G. (1995). Journal of Geophysical Research
  100(D8), 16415-16430 (dust flux ratio, through Kok et al. 2012).

Also read: Bitzer, K., Salas, R. (2001). Simulating carbonate and mixed
carbonate-clastic sedimentation using predator-prey models. In: Merriam,
D., Davis, J.C. (eds.), Geologic Modeling and Simulation: Sedimentary
Systems. Kluwer, 169-204 (doi 10.1007/978-1-4615-1359-9_10). Its
one-dimensional Mola de Xert column (Table 2; 142 m measured, 70 m
initial depth, 15 m marls, about 35 m orbitoline and green algae
limestone, a 5–10 m coral boundstone near 59 m, then rudist and green
algae floatstone with lime mud) is the first producer benchmark.
Tsoar, H., Pye, K. (1987). Dust transport and the question of desert
loess formation. Sedimentology 34, 139-153
(doi 10.1111/j.1365-3091.1987.tb00566.x).

All papers needed for Phase 5 are now in hand.
