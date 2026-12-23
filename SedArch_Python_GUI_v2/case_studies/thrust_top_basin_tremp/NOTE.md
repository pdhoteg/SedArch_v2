# Thrust-sheet-top basin over a low-angle detachment (Tremp-Graus analog)

Reference: Clevis Q. (2003). Three-dimensional modelling of thrust-
controlled foreland basin stratigraphy. PhD thesis, Utrecht University,
Geologica Ultraiectina 226, chapter 4. Field analog: the Montanyana Group
of the Tremp-Graus basin passing into the Hecho Group turbidites of the
Ainsa basin (Nijman 1998). See also Chanvry et al. (2018) for the Tremp-
Graus–Ainsa source-to-sink system.

## What the thesis shows

The set-up (75 × 75 km) has three parts:
- an orogenic wedge in the north;
- a thrust-sheet-top basin between the wedge and a frontal thrust;
- a marine basin west of a lateral ramp.

The two thrusts take turns at 5 m/kyr. The wedge thrust is active
0-0.2 and 0.5-1.0 Myr. The frontal thrust is active 0.2-0.5 and
1.0-1.5 Myr; it carries the basin over a detachment of 2, 4 or 6°, which
lifts it at 5 tan(angle) m/kyr. Regional flexural subsidence is about
0.35 m/kyr (EET 15 km), or 0.18 m/kyr for EET 30 km in exp. 4. An axial
river enters from the east and spills over the lateral ramp into the
marine basin.

Results (Sec. 4.3):
- **Platform fill at 1.5 Myr** falls with the angle: about 400, 250, 175
  and 80 m for exp. 1-4. In exp. 3 and 4 the platform ends about 50 m
  above the base level.
- **Detachment phases:** while the detachment moves, the axial delta
  progrades. Deep-water lobes then build in the marine basin above
  0.5 m/kyr.
- **Quiet phases:** the delta retreats and the marine basin gets a
  condensed section.
- **Steep detachments:** the platform is incised (exp. 3: an incised
  valley by 1.25 Myr).
- **Grain size and carbonate:** the sand share rises with the angle.
  Carbonate forms thin onlaps in exp. 2 and is absent in exp. 3.
- **Mass flows:** delta-front collapse below 15 m of water feeds them
  into the marine basin.

## Set-up (`make_case.py`)

- **Grid and time:** 500 m cells, 151 × 151 (75 × 75 km); 150 steps of
  10 kyr.
- **Initial surface:** flat; the wedge at +5 m, the rest at −1 m.
- **Lateral ramp** at x = 20 km. The marine basin to the west gets only
  the regional subsidence.
- **Wedge thrust:** a `[[fault]]` fault-bend profile, 20° ramp, 5 km
  detachment, y = 62.5 km, at 5 m/ka while active.
- **Frontal thrust:** a `[[fault]]` fault-bend profile, 30° ramp, 1.5 km
  detachment, y = 7.5 km. Its traces run from x = 80 km to the lateral
  ramp.
- **Uplift over the detachment:** a `[[tectonics]]` map over the platform
  domain, at 5 tan(angle) m/ka while the frontal thrust moves.
- **Regional subsidence:** a `[[tectonics]]` map rising from 0.8× to 1.2×
  northward. The mean is 0.35 m/ka, or 0.18 m/ka in EXP4.
- **Axial river:** a `[[channel]]` source at the east edge (y = 35 km)
  with 4000 km3/kyr of water and 0.4 km3/kyr of sediment (10 % sand), as
  in chapter 3. The sediment is entered as its long-term mean rate,
  0.0126752 m3/s (0.00126752 sand, 0.0114077 clay).
- **Wedge erosion:** stream power (erodibility 20, transport 1e7) on the
  wedge `[[bedrock_unit]]`, plus hillslope diffusion.
- **Dispersion:** factor 100 m2/ka; full strength from 0 to −15 m, then
  0.2 at −50 m and 0.05 below −200 m and on land.
- **Slope failure:** critical angles gravel 30°, sand 20°, clay 8°. The
  runout angle is 2° and the turbidite angle 0.3° (fine fraction
  < 0.05 mm).
- **Carbonate** grows where no clastics arrive: 0.1 m/ka at most, shut
  down by clastic input.
- **Sea level:** 100 kyr cycles of 7.5 m.
- **Also on:** provenance, facies, systems tracts and the budget.

| run | detachment | regional subsidence | uplift while the detachment moves |
|---|---|---|---|
| EXP1_2DEG | 2° | 0.35 m/ka | 0.175 m/ka |
| EXP2_4DEG | 4° | 0.35 m/ka | 0.350 m/ka |
| EXP3_6DEG | 6° | 0.35 m/ka | 0.526 m/ka |
| EXP4_4DEG_EET30 | 4° | 0.18 m/ka | 0.350 m/ka |

## Results (`compare_case.py`)

| measure | EXP1 | EXP2 | EXP3 | EXP4 |
|---|---|---|---|---|
| platform fill at 1.5 Myr (m) | 242 | 210 | 177 | 177 |
| thesis (m) | ~400 | ~250 | ~175 | ~80 |
| platform against the base level at the end (m) | −62 | +45 | +152 | +274 |
| thesis | — | — | ~+50 | ~+50 |
| marine rate, detachment 0.2-0.5 Myr (m/kyr) | 0.133 | 0.177 | 0.210 | 0.161 |
| marine rate, quiet 0.5-1.0 Myr (m/kyr) | 0.139 | 0.155 | 0.172 | 0.177 |
| marine rate, detachment 1.0-1.5 Myr (m/kyr) | 0.160 | 0.191 | 0.227 | 0.206 |
| shoreline x at the end of phases 1-4 (km) | 71.5 / 68.5 / 73.5 / 73.5 | 71.5 / 60.5 / 73.0 / 65.0 | 71.5 / 36.5 / 67.5 / 40.5 | 60.5 / 20.0 / 52.5 / 22.0 |
| deepest axis incision, last phase (m) | 6.7 | 12.4 | 19.2 | 13.0 |
| sand share on the platform, detachment phases | 0.09 / 0.14 | 0.10 / 0.14 | 0.20 / 0.19 | 0.20 / 0.21 |
| carbonate share, phases 1-4 | 0.04 / 0.03 / 0.02 / 0.01 | 0.04 / 0.10 / 0.02 / 0.05 | 0.04 / 0.04 / 0.02 / 0.05 | 0.04 / 0.01 / 0.01 / 0.00 |
| slope failure moved (km3) | 420 | 409 | 401 | 397 |
| of it carried on by turbidity currents (km3) | 364 | 353 | 346 | 342 |

The shoreline is measured along the basin axis (y = 35 km), and its x
falls as the delta progrades west. The river enters at x = 75 km and the
lateral ramp is at x = 20 km.

## What the case shows

- **Trend with the angle.** The steeper the detachment, the thinner the
  platform fill: 242, 210 and 177 m for 2, 4 and 6°, against 400, 250
  and 175 m in the thesis. The higher the platform ends, the more of the
  supply bypasses to the marine basin. The deep-water rate during the
  detachment phases rises from 0.13-0.16 m/kyr at 2° to 0.21-0.23 m/kyr
  at 6°. The sand share rises with the angle, as in the thesis.
- **Tectonic rhythm.** In EXP3 and EXP4 the axial delta progrades while
  the detachment moves and retreats while it is quiet:
  - EXP3: x 71.5 → 36.5 → 67.5 → 40.5 km;
  - EXP4: it reaches the lateral ramp at x 20 km.

  The marine rate also falls in the quiet phase for the steep runs, but
  only a little, so no true condensed section forms. In EXP1 the platform
  subsides faster than it is lifted, and the delta never leaves the east
  half.
- **Incision.** It deepens with the angle (up to 19 m in EXP3). It stays
  far shallower than an incised valley, because the river is a
  `[[channel]]` that spreads its load (`rework_factor`) rather than
  cutting.
- **Mass flows.** Slope failure is the main way sediment crosses the
  ramp. About 400 km3 is moved over the run in every case, 85 % of it
  carried on by turbidity currents, out of about 1070 km3 deposited.
  The turbidites spread widely, so no part of the marine basin reaches
  the thesis's 0.5 m/kyr lobes: the rates are means over the whole basin
  west of the ramp.
- **Limitations.**
  - **EXP2 to EXP4 overshoot the end height.** The thesis's +50 m holds
    for exp. 3-4, but the model gives +45 to +274 m, and EXP4 too much
    fill (177 against 80 m). The basin is lifted in place: the thesis
    also moves its fill 1.5 km south per active phase, onto the
    subsiding footwall, and its flexure responds to the loads in 3-D.
    Here the subsidence is prescribed at the rates of Table 4.1, so a
    thicker lithosphere (EXP4) does not lower the subsidence under the
    growing load.
  - **The collapse law.** SedArch's slope failure works by critical
    angle, where the thesis uses a delta-front collapse law below 15 m
    of water. It fails more often and more evenly, smearing the lobes.

## Files

- `make_case.py`: builds the four runs, `maps/` and `curves/`.
- `run_case.py`: builds, runs and compares.
- `compare_case.py`: the tables above, `comparison.png` per run and
  `comparison_all.png`.
- `<run>/output/result.gridb` is not in the repository (over 50 MB);
  `python case_studies/thrust_top_basin_tremp/run_case.py` rebuilds and
  reruns the case.
