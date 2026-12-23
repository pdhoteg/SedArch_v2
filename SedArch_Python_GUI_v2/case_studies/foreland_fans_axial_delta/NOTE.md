# Proximal foreland basin: transverse alluvial fans and an axial delta

Reference: Clevis Q., de Boer P.L., Nijman W. (2004). Differentiating the
effect of episodic tectonism and eustatic sea-level fluctuations in
foreland basins filled by alluvial fans and axial deltaic systems:
insights from a three-dimensional stratigraphic forward model.
Sedimentology 51, 809-835. Also Clevis Q. (2003), PhD thesis, Utrecht
University, chapter 3.

## What the paper shows

The set-up (Fig. 2) is a 75 × 75 km proximal foreland basin on 500 m
cells:
- an orogenic wedge north of a hinterland-dipping thrust with a 20°
  ramp, moving at 5 m/kyr in 250 kyr pulses;
- flexural subsidence while the thrust moves: about 0.23 m/kyr at the
  front and 0.15 m/kyr at the far side;
- an axial river entering the east edge 25 km from the south edge, with
  4000 km3/kyr of water and 0.4 km3/kyr of sediment (10 % sand);
- initial slopes of 0.0005 on the delta plain, 0.0025 on the delta front
  and 0.0001 in the shallow-marine embayment, which is open to the west;
- 100 kyr eustatic cycles of 7.5 m; about 2 Myr.

Results:
- **Shoreline:** it retreats while the thrust moves, because flexural
  subsidence floods the delta. It progrades in quiescence, a forced
  progradation at the delta's equilibrium slope of about 0.0025.
- **Fans:** they retreat toward the front while the thrust moves and
  prograde in quiescence.
- **Rates (Fig. 6c-d):** the alluvial rate follows the tectonics, the
  marine rate the eustasy.
- **Filling:** at 1.9 Myr the marine embayment is almost entirely filled.

## Set-up (`make_case.py`)

- **Grid and time:** 500 m cells, 151 × 151 (75 × 75 km); 10 kyr steps,
  200 steps (250 for PULSE400_SL40). Model x runs east, y north.
- **Initial surface:** the thesis's slopes. The embayment runs from
  −51 m at the west edge to −7.5 m at x = 50 km, then the delta plain
  rises to +5 m at the inlet. The wedge, north of y = 50 km, starts as
  low land at +20 m rising 0.0005 northward.
- **Thrust:** a `[[fault]]` with a fault-bend profile, 20° ramp and 5 km
  detachment, at y = 50 km. It moves at 5 m/ka, scaled by a pulse curve
  (1 while active, 0 while quiet).
- **Flexural subsidence:** a `[[tectonics]]` map of 0.23 m/ka at the
  front falling to 0.15 m/ka at the south edge, on the same pulse curve.
- **Axial river:** a `[[channel]]` source at the east edge (y = 25 km)
  with 0.4 km3/kyr of sediment (10 % sand, 90 % clay).
  - **Water factor of 100.** The river spreads its load by diffusion
    along its profile, with a diffusivity that grows with the
    flow^1.2.
  - At the thesis's 127 m3/s the river built a cone 2 km high at the
    inlet and a plain sloping about 0.08.
  - The `factor` multiplies the water but not the sediment. Tests over
    300 ka gave slopes of about 0.02 at a factor of 10 and 0.01 at 30
    and 100; 100 also kept the inlet node low. The full runs then give
    0.0025-0.004 in the quiet phases from 750 ka.
  - Raising the `[stream_power]` transport (1e8, 1e9) did not change the
    cone, since that cap applies to the rivers fed by rain, not to the
    `[[channel]]` source.
- **Wedge erosion:** `[stream_power]` with erodibility 20, runoff 1 m/a
  and transport 1e7. It acts on the wedge `[[bedrock_unit]]`, which sheds
  30 % gravel, 20 % sand and 50 % clay. Hillslope diffusion is 20 m2/ka
  with a critical slope of 0.6.
- **Dispersion:** factor 100 m2/ka. It is at full strength from +0 to
  −15 m (wave base), 0.2 at −50 m, and 0.05 below −200 m and on land.
- **Carbonate** grows where no clastics arrive: 0.1 m/ka at most.
- **Also on:** provenance (wedge against axial), facies, systems tracts
  and the budget.

Chosen here, not taken from the thesis: the wedge erodibility, the grain
sizes, the initial depths of the embayment, the diffusion factor, the
fractions of the eroded wedge and the water factor of the axial river.

| run | thrust | eustasy |
|---|---|---|
| REF | 250 kyr pulses, 5 m/ka | 100 kyr, 7.5 m |
| NO_EUSTASY | 250 kyr pulses, 5 m/ka | none |
| STEADY_THRUST | steady, 2.5 m/ka (same total slip) | 100 kyr, 7.5 m |
| PULSE400_SL40 | 400 kyr pulses, 5 m/ka, 2.5 Myr | 40 kyr, 7.5 m (Sec. 3.3.5) |

## Results (`compare_case.py`)

The values are at the end of each pulse. The shoreline is the
westernmost land node along the axis (y = 25 km), so x falls as the
delta progrades; 0 means the delta has reached the west edge. Fan reach
is the median distance south of the front over which the pulse's
deposit is at least 30 % gravel.

REF:

| pulse (ka) | thrust | shoreline x (km) | fan reach (km) | delta-plain slope |
|---|---|---|---|---|
| 0-250 | active | 62.5 | 0.5 | 0.0085 |
| 250-500 | quiet | 46.0 | 4.0 | 0.0060 |
| 500-750 | active | 49.0 | 3.5 | 0.0074 |
| 750-1000 | quiet | 0.0 | 7.5 | 0.0024 |
| 1000-1250 | active | 33.5 | 5.5 | 0.0066 |
| 1250-1500 | quiet | 0.0 | 11.0 | 0.0036 |
| 1500-1750 | active | 0.0 | 9.0 | 0.0037 |
| 1750-2000 | quiet | 0.0 | 12.0 | 0.0037 |

The rates are compared over 0-1000 ka, while the embayment still holds
sea. A quadratic trend in time is removed first, because the filling of
the basin dominates the raw rates. The table gives the share of the
variance (R²) explained by the thrust activity and by the sea level.

| run | alluvial: thrust | alluvial: sea level | marine: thrust | marine: sea level | sea left in the embayment at 1.9 Myr |
|---|---|---|---|---|---|
| REF | 0.02 | 0.40 | 0.16 | 0.17 | 0 % |
| NO_EUSTASY | 0.02 | — | 0.11 | — | 0 % |
| STEADY_THRUST | — | 0.45 | — | 0.55 | 0 % |
| PULSE400_SL40 | 0.02 | 0.25 | 0.15 | 0.11 | 0 % |

## What the case shows

- **The tectonic rhythm of the shoreline matches.** In REF the
  shoreline steps back in the active phases and forward in the quiet
  ones until the basin is full (x 62.5 → 46 → 49 → 0 → 33.5 km). With
  steady thrusting it only progrades (63 → 52 → 33 → 21.5 → 0 km). The
  pulses, not the eustasy, set the rhythm: NO_EUSTASY follows nearly
  the same path as REF (68.5 → 45.5 → 45.5 → 0 → 31.5 km), but holds
  its place in the 500-750 ka phase instead of stepping back.
- **The fans match.** The gravel fans pull back while the thrust moves
  and advance in quiescence (REF: 4.0 → 3.5, 7.5 → 5.5 and 11.0 →
  9.0 km). With steady thrusting they only advance (0 to 8.5 km).
- **The delta-plain slope matches in quiescence:** 0.0024-0.004 in the
  quiet phases from 750 ka (0.006 in the first), against the thesis's
  0.0025. It is steeper in the active phases (0.004-0.009), when the
  delta backfills.
- **The marine rate follows the sea level, the alluvial rate does not
  follow the tectonics.** After the trend is removed, the sea level
  explains part of both rates (REF 0.40 and 0.17; STEADY_THRUST 0.45
  and 0.55). The thrust pulses explain only 0.11-0.16 of the marine
  rate: it rises while the thrust moves and floods the delta. They
  explain almost none of the alluvial rate. In the thesis the alluvial
  rate follows the tectonics.
- **Limitations.**
  - **Single steps depend on rounding.** A change in the last digit of a
    curve value grows until the shoreline of one step differs by many
    kilometres. Use the pattern over the phases, not single steps.
  - **The basin fills about twice too early.** The embayment has no sea
    left by about 1 Myr in quiet phases, against almost filled at
    1.9 Myr in the thesis.
    - The axial river leaves its whole load in the grid (801 km3 of
      800 supplied, plus carbonate), and the wedge fans add 604 km3.
    - The axial load alone roughly matches the space made by 1.9 Myr:
      about 110 km3 initial plus about 710 km3 of subsidence.
    - So in this set-up the fans, whose erodibility was chosen here,
      supply too much. In the thesis, some sediment also leaves the
      grid along the axis; here the west edge holds it.
    - Once the sea is gone, the rates after 1 Myr cannot test the
      thesis.
  - **The source node holds a spike.** The node at the inlet keeps up
    to 2.4 km of sediment that the river has not yet carried off. The
    slope measure leaves out the 3 km next to the inlet.
  - **The axial river is a calibrated diffusion.** The water factor of
    100 is a fit to the thesis's delta-plain slope, not its discharge.
  - **PULSE400_SL40:** the fan reach of the 2000-2400 ka quiet phase is
    0, because the basin is full and the fan deposit of that phase is
    thin. The thesis's channel-belt architecture (Sec. 3.3.5) is not
    measured.

## Files

- `make_case.py`: builds the four runs, `maps/` and `curves/`.
- `run_case.py`: builds, runs and compares.
- `compare_case.py`: the tables above, `comparison.png` per run (rates,
  deposit map, axial section) and `comparison_all.png`.
- `<run>/output/result.gridb` is not in the repository (over 50 MB);
  `python case_studies/foreland_fans_axial_delta/run_case.py` rebuilds
  and reruns the case.
