# Congo deep-sea fan, last 210 ka — advanced case

Reference: Laurent D., Picot M., Marsset T., Droz L., Rabouille C.,
Granjeon D., Ferry J.-N., Babonneau N. (2020). Stratigraphic forward
modelling of the Late Quaternary Congo deep-sea fan: role of climate in
the architecture of deep-marine turbidite systems. *Marine Geology* 429,
106334. doi:10.1016/j.margeo.2020.106334

The paper models the Quaternary Congo fan (last 210 ka) with a
stratigraphic forward model in 5 ka steps. It infers the sediment supply
of four progradation-retrogradation cycles and links the lobe position to
supply and to the climate (precession). This case rebuilds the experiment
in SedArch and uses several of the newer processes together: growth
sources with time curves, depth-dependent dispersion, pelagic and
hemipelagic rain, organic carbon, compaction, flexure, slope failure,
facies rules, systems tracts, budget, checkpoints, a stability report,
synthetic seismic and wells, and NetCDF export.

## What the paper observes and concludes

- Total supply about 7500 km³ (decompacted) over 210 ka, in four cycles:
  A 210-130 ka 1996 km³, B 130-85 ka 1097 km³, C 85-15 ka 3446 km³,
  D 15-0 ka 962 km³.
- The main avulsions occur about 200 km from the canyon mouth.
- During the progradation of 38-28 ka the lobes reach more than 700 km
  beyond the mouth.
- The terminal lobes are muddy: 82 ± 4 % mud in cores.
- The lobe cycles follow the supply, which follows the climate
  (precession-paced discharge with sediment lagging the water).

## Set-up (`make_case.py`)

| item | value |
|---|---|
| grid | 6 km cells, 231 × 79 (1386 × 474 km); fan axis along y = 234 km |
| time | 210 ka to present, 210 steps of 1 ka (the paper used 5 ka) |
| initial surface | canyon, upper fan, abyssal plain profile down the axis; Gaussian bumps for the older fan lobes |
| source | 3 × 3 cells at the canyon mouth (x = 558 km); sand (two classes) and mud as growth sources in km³/kyr |
| transport | dispersion factor 5000, stronger in shallow water (`level_curve`); S2 adds a water-discharge time curve |
| sea level | schematic last-glacial curve, 0 to -125 m |
| other processes | pelagic 0.002 m/ka + hemipelagic 0.05 m/ka within 30 km of the shore; organic carbon (OMZ 200-600 m); compaction; flexure Te 15 km; slope failure |
| facies | channel_lobe_sand, levee_lobe_fringe, hemipelagic_mud |
| outputs | systems tracts (`sequence.csv`), budget (`budget.csv`), checkpoint at step 70, synthetic seismic (dip and strike lines, 40 Hz) and four wells (W1-W4, LAS); S2 also exports `model.nc` |

Scenarios:

| scenario | supply | sand fraction | water discharge |
|---|---|---|---|
| S1_constant | 37 km³/kyr | 27 % | constant |
| S2_precession | 37 km³/kyr mean, sawtooth 23 kyr, ±50 %, 5 kyr behind the water | 24-30 % with sea level | sinusoid 23 kyr, ±25 % |
| S3_cycles | the published cycle volumes A-D | 24-30 % with sea level | constant |

Simplifications, compared with the paper:

- The paper's volumes are decompacted; here the supply is exact and the
  deposits are compacted.
- Turbidity currents and channel avulsion are not modelled explicitly;
  the fan is built by diffusion-like dispersion of the supplied classes.
- The sea-level and climate curves are schematic.

## Running

```bash
python case_studies/congo_fan/run_case.py
```

Each run takes about 25 min. `compare_case.py` prints the measures and
writes `<scenario>/output/comparison.png` and `comparison_all.png`.

## Results

| measure | observed | S1_constant | S2_precession | S3_cycles |
|---|---|---|---|---|
| supply (km³) | 7500 | 7770 | 7809 | 7501 |
| deposit today, compacted (km³) | — | 7709 | 7545 | 7436 |
| cycle A / B / C / D deposit (km³) | 1996 / 1097 / 3446 / 962 | 2797 / 2073 / 2313 / 525 | 2697 / 1989 / 2261 / 597 | 1889 / 1175 / 3328 / 1044 |
| sand lobe front 38-28 ka (km beyond the mouth) | > 700 | 732 | 762 | 654 |
| furthest sand lobe front (km) | — | 768 | 798 | 798 |
| median sand depocentre (km) | ≈ 200 (avulsions) | 690 | 42 | 30 |
| mud in the lobes (x > 1000 km) | 82 ± 4 % | 86 % | 86 % | 88 % |
| TOC of the lobe deposits (wt %) | — | 0.14 | 0.13 | 0.13 |
| fan length (5 m on the axis) / width at 900 km (km) | — | 822 / 114 | 822 / 114 | 822 / 114 |

Mean sand lobe front per cycle (km beyond the mouth) and its trend
(km/kyr, + = progradation):

| cycle | S1 | S2 | S3 |
|---|---|---|---|
| A 210-130 ka | 573, +6.7 | 547, +4.4 | 711, +3.5 |
| B 130-85 ka | 712, +0.4 | 707, +1.4 | 771, +0.8 |
| C 85-15 ka | 733, +0.3 | 729, +0.4 | 655, -0.9 |
| D 15-0 ka | 720, -2.1 | 714, -3.7 | 590, -8.3 |

## What the case shows

**Reproduced:**

- **The supply budget.** With the published cycle volumes (S3) the
  deposits match the supply per cycle within 10 % after compaction,
  pelagic input and slope failure. The budget table closes.
- **Lobes beyond 700 km in 38-28 ka.** S1 and S2 put the sand lobe front
  at 730-760 km beyond the mouth in that window, as observed.
- **Muddy terminal lobes.** 86-88 % mud against 82 ± 4 % in cores.
- **Climate-paced lobe cycles.** Only the precession scenario (S2) gives
  repeated lobe advance and retreat: the sand front swings between about
  250 and 790 km and the sand depocentre jumps between the upper fan and
  the lobes with a 23 kyr period. Constant supply (S1) only progrades.
- **Retreat in the last cycle.** All three scenarios retreat after 15 ka;
  S3 retreats most because its cycle D supply is small.

**Not reproduced or uncertain:**

- **The avulsion distance.** The sand depocentre is either near the mouth
  (0-50 km) or in the distal lobes (> 650 km), never at the 200 km
  avulsion node. Dispersion has no channel to avulse from, so the 200 km
  node cannot appear.
- **Cycle C progradation.** The paper's largest cycle (C) is a
  progradation; in S3 the front retreats slightly over C because the
  extra supply thickens the upper fan rather than pushing the lobes out.
- **Cycle volumes in S1 and S2.** With constant or precession supply the
  cycle volumes follow the cycle lengths, not the published values.

## Files

- `make_case.py`: builds the maps, curves and run files.
- `run_case.py`: builds, runs and compares.
- `compare_case.py`: computes the measures and draws the figures.
- `maps/`, `curves/`, `<scenario>/run.toml`: generated inputs.
- `<scenario>/output/`: results, budget, systems tracts, SEG-Y, LAS,
  checkpoint, `comparison.png`; `S2_precession/output/model.nc`.
- `comparison_all.png`: lobe front of all scenarios.
