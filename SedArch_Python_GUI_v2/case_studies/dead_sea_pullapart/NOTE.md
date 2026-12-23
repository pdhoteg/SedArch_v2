# Restraining and releasing bends on a strike-slip fault (Dead Sea Fault)

Reference: Heckenbach E.L., Brune S., Glerum A.C., Granot R., Hamiel Y.,
Sobolev S.V., Neuharth D. (2024). 3D interaction of tectonics and surface
processes explains fault network evolution of the Dead Sea Fault.
Tektonika 2(2), 33-52. doi:10.55575/tektonika2024.2.2.75

## What the paper shows

The paper couples a 3-D visco-plastic lithosphere (ASPECT) with
landscape evolution (FastScape) on a 500 m mesh. The set-up:
- two 300 km transform segments with a strike-perpendicular offset of
  20 km, linked in a restraining bend and a releasing bend;
- 5 mm/yr of sinistral slip for 20 Myr;
- Kf = 0.5e-5 m^0.2/yr in the reference (1e-5 high, 0.25e-5 low, 1e-40
  for no surface processes), with hillslope diffusion of 1e-2 m2/yr;
- a local base level 500 m below the regional one.

Results (Sec. 3):
- **Timing:** the faults localize at about 2 Myr. The basin floor
  subsides from about 5 Myr at about 0.6 mm/yr.
- **Basement depth:** about 10 km with sediment, under 4 km without.
  The sediment load more than doubles the basin depth.
- **Restraining-bend range:** 2 km high at high Kf, more than 6 km
  without surface processes.
- **Where the fill comes from:** only about 30 % arrives along strike
  from the restraining bend. About 70 % comes from the areas bordering
  the basin.
- **Basin shape:** the border faults are about 10 km apart.

## Set-up (`make_case.py`)

- **Grid and time:** 2 km cells, 241 × 61 (480 × 120 km); 200 steps of
  100 kyr (20 Myr). Model x runs along the transform (east is the
  paper's north), y across it.
- **Initial surface:** a 300 m plateau. The local base level is a lake
  at −500 m.
- **Fault:** one sinistral `[[fault]]` trace at 5 m/ka from 2 Myr (the
  localization phase). It has a restraining step at x 30-150 km and a
  releasing step at x 240-390 km, each with a 20 km offset. Deformation
  decays over 5 km on both sides.
- **Effective dip of 33°.** The faults are kinematic, so the throw at
  each step is the opening times tan(dip).
  - 33° gives about 0.22 mm/yr of tectonic subsidence. That is under
    4 km in 18 Myr, the paper's basin without surface processes.
  - The sediment load (local isostasy, `[flexure]` Te = 0, sediment
    2300 and mantle 3300 kg/m3) raises this to the paper's 0.6 mm/yr
    and 10 km.
  - A 60° dip gave 0.55 mm/yr before loading and 27 km with it.
- **Erosion:** `[stream_power]` with m = 0.4 and n = 1, at a runoff of
  0.1 m/a. The erodibility is converted from the paper's Kf so that
  k Q^m = Kf A^m (12.55 m/ka per (m3/s)^0.4 for the reference).
  - **Transport cap:** `transport = 1e10`, so the rivers carry what
    they cut, as in FastScape. With 1e8 the cap limited the erosion, and
    the three Kf runs gave the same fill (about 3900 km3) and the same
    4.3 km range.
  - **Other surface processes:** hillslope diffusion of 10 m2/ka (the
    paper's value) and lake-floor dispersion of 2 m2/ka.
- **Provenance:** the rock is split into three `[[bedrock_unit]]` areas:
  - `restraining_bend`: x < 215 km, the bend and the segment beyond;
  - `basin_margins`: x 215-415 km;
  - `northern_segment`: x > 415 km.

  "Along strike" is the first and the last together.
- **NO_SP** has no surface processes. It also has no dispersion and no
  load: the empty basin carries no water, as in the 3-D model.

| run | Kf (m^0.2/yr) | erodibility | sediment load |
|---|---|---|---|
| REF | 0.5e-5 | 12.55 | yes |
| HIGH_KF | 1e-5 | 25.1 | yes |
| LOW_KF | 0.25e-5 | 6.28 | yes |
| NO_LOAD | 0.5e-5 | 12.55 | no |
| NO_SP | none | — | no |

## Results (`compare_case.py`)

| measure | REF | HIGH_KF | LOW_KF | NO_LOAD | NO_SP | paper |
|---|---|---|---|---|---|---|
| basin fill (km3) | 8460 | 6474 | 7179 | 2093 | 1 | — |
| along strike (%) | 39 | 25 | 37 | 33 | — | ~30 |
| deepest basement (km) | −9.3 | −10.0 | −9.3 | −3.9 | −3.4 | ~10 with sediment, < 4 without |
| thickest fill (km) | 8.8 | 9.5 | 9.6 | 3.4 | 0 | — |
| basin-floor subsidence 5-20 Myr (mm/yr) | 0.57 | 0.63 | 0.60 | 0.21 | 0.21 | ~0.6 |
| fill > 500 m: length × width (km) | 200 × 30 | 200 × 20 | 200 × 24 | 174 × 14 | 0 | border faults ~10 apart |
| restraining-bend range (km) | 2.2 | 1.3 | 3.1 | 0.4 | 5.2 | 2 (high Kf) to > 6 (none) |

Depths and fill skip single-node spikes: a node more than 3 km off the
3 × 3 median of its neighbourhood takes that median. One REF node on the
fault trace holds 16.5 km of fill, between neighbours of 8-9.5 km. A
finer threshold would also cut the real trough, which is steep across
strike on 2 km cells.

## What the case shows

- **The sediment load sets the basin depth.** With the load, the
  basement reaches 9.3-10 km and the floor subsides at 0.57-0.63 mm/yr,
  as in the paper. Without it (NO_LOAD, NO_SP) it stays under 4 km at
  0.21 mm/yr.
- **Erodibility controls the range.** The restraining-bend range falls
  as Kf rises: 5.2 km without surface processes, then 3.1, 2.2 and
  1.3 km for low, reference and high Kf. This follows the paper's trend
  from more than 6 km to 2 km.
- **Most fill comes from the basin margins.** About 60-75 % comes from
  the shoulders of the basin; 25-39 % arrives along strike, against
  about 30 % in the paper.
- **Limitations.**
  - **The fill is too wide.** The thick fill is 20-30 km wide, against
    border faults about 10 km apart. The kinematic fault spreads its
    throw over 5 km on each side, and the 2 km cells cannot hold a
    narrower trough.
  - **Faults are prescribed.** They do not form, migrate or link by
    themselves. The paper's main result, that surface processes change
    which faults stay active, cannot be tested here. The case tests the
    response of the surface and the fill to a given fault network.
  - **REF is not between HIGH_KF and LOW_KF.** Its fill is larger than
    either. It takes more from the restraining bend (2163 km3, against
    988 and 1853). The drainage divides around the basin probably
    respond to small differences, so one run can capture more of the
    bend's catchments; this was not tested further.
  - **Isostasy is local** (Te = 0), where the paper has a 3-D
    lithosphere.

## Files

- `make_case.py`: builds the five runs, `maps/` (initial surface and the
  bedrock units) and `curves/`.
- `run_case.py`: builds, runs and compares.
- `compare_case.py`: the table above, `comparison.png` per run and
  `comparison_all.png`.
- `<run>/output/result.gridb` is not in the repository (over 50 MB);
  `python case_studies/dead_sea_pullapart/run_case.py` rebuilds and
  reruns the case.
