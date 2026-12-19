# Gulf of Lions outer shelf, 530 ka to the present — validation case

Reference: Rabineau M. et al. (2005). Sedimentary sequences in the Gulf of
Lion: a record of 100,000 years climatic cycles. Marine and Petroleum
Geology 22, 775-804. Borehole PRGL1-4 (PROMESS1): age model and fine sand
from Frigola (2020, PANGAEA), in `data/`.

## What the paper observes

- Profile P1046 (km 38-70 from the coast) shows five sequences, S1 to S5.
  Each is a pair of prisms: PI (prodelta) and PII (lowstand shoreface).
  The sequences are separated by the erosion surfaces D30 to D70.
- S3, S4 and S5 are MIS 8, 6 and 2. The sequences thicken seaward, and the
  youngest are the thickest (S4: 62 ms TWT at km 63).
- The deposits above D30 (429 ka) are 65 / 79 / 88 / 106 m thick at
  km 38 / 48 / 58 / 66. The sea floor lies at 94-100 m depth, and the shelf
  break at km 69.5, 110-120 m deep.
- PRGL1-4 on the upper slope (km 86, 298.5 m water depth) has 301 m of
  deposits in 530 kyr. The thickest interval is 400-530 ka (102 m).
- The paper's model (test 6) uses a 0.5 m/km initial slope and subsidence
  as a tilt reaching 250 m/Myr at 70 km. Tests 3-5 used 525 m/Myr. Sea
  level follows an isotope curve, and the supply is 6 km3/Myr.

## Set-up (`make_case.py`)

- **Grid and time:** a dip strip 100 km × 5 km of 500 m cells; 530 steps
  of 1 kyr (model t = 530 − age).
- **Sea level:** Spratt and Lisiecki (2016), long PC1, set to 0 m for the
  last 5 kyr.
- **Subsidence:** a tilt about a hinge 13 km landward, as in Leroux et al.
  (2014): 250 m/Myr at km 70, or 525 m/Myr in B_525.
- **Initial surface:** restored from today's depth plus the deposits less
  the subsidence (−92 m at km 68). It keeps the paper's 0.5 m/km outer
  shelf, then slopes to the depth PRGL1-4 had at 530 ka.
- **Supply:** 146 km3/Myr into the strip, from the section volumes ×1.4
  for compaction. The split is sand 0.25, silt 0.35, clay 0.40, entering
  at the coast.
- **Dispersion:** factor 150 m2/ka (as in the Leroux et al. 2014 case),
  times a level curve. The curve is calibrated here (see below): storms
  and waves keep full strength down to −90 m, 0.6 at −130 m, 0.2 at
  −170 m, and fall to 0.03 at −250 m and 0.006 below −400 m.

| run | subsidence | supply |
|---|---|---|
| A_250 | 250 m/Myr | 146 km3/Myr constant |
| A_250_glacial | 250 m/Myr | 146 km3/Myr mean, 3× at −125 m |
| A_250_paperflux | 250 m/Myr | the paper's 6 km3/Myr per km (30 km3/Myr) |
| B_525 | 525 m/Myr | 146 km3/Myr |

## Calibration of the level curve

The level curve was the one free choice; four versions were tried with
A_250.

| curve | PRGL1-4 floor (obs 298.5 m) | 530 kyr deposit (obs 301 m) | shelf break |
|---|---|---|---|
| shallow storms (full to −50 m), factor 150 | 377 m | 222 m | km 81, 239 m |
| same, factor 300 | 254 m | 345 m | — |
| deep storms (full to −90 m), factor 150 — adopted | 304 m | 295 m | km 83.5, 274 m |
| deep storms, factor 300 | 264 m | 335 m | — |

## Results (`compare_case.py`)

| measure | observed | A_250 | A_250_glacial | A_250_paperflux | B_525 |
|---|---|---|---|---|---|
| PRGL1-4 sea floor (m) | 298.5 | 304 | 307 | 528 | 653 |
| PRGL1-4 deposit, 530 kyr (m) | 301 | 295 | 292 | 71 | 120 |
| sea floor km 38 / 58 / 70 (m) | 96 / 96 / 131 | 85 / 154 / 199 | 87 / 156 / 201 | 142 / 195 / 246 | 134 / 214 / 274 |
| above D30, km 38 / 48 / 58 / 66 (m) | 65 / 79 / 88 / 106 | 61 / 52 / 45 / 37 | 60 / 50 / 43 / 35 | 13 / 11 / 6 / 0 | 102 / 105 / 109 / 109 |
| shelf break | km 69.5, 110-120 m | km 83.5, 274 m | km 83.5, 276 m | km 75, 287 m | km 73.5, 302 m |

A_250 horizons in PRGL1-4 (depth below the floor, simulated / observed):

| horizon | simulated (m) | observed (m) |
|---|---|---|
| 100 ka | 61 | 67 |
| 200 ka | 141 | 124 |
| 300 ka | 216 | 159 |
| 400 ka | 258 | 199 |
| 500 ka | 289 | 292 |

The 100 and 500 ka horizons fit; the middle three sit 17-59 m too deep.

The lowstand shorelines of S3, S4 and S5 lie today at 138, 154 and 137 m.
The tops of PII are observed at about 141, 129 and 98 m.

## What the case shows

- **Borehole:** with the deeper storm curve, A_250 matches the borehole.
  The floor is 304 m against 298.5 m, and 295 m of deposit against 301 m.
- **Borehole time split:** too much is laid in 100-300 ka and too little
  in 400-530 ka (37 m against 102 m). The early sediment stays on the
  shelf and reaches the slope only once the shelf has filled.
- **Shelf shape:** the shelf has the wrong form. Diffusion makes a ramp
  that deepens seaward (85 → 199 m from km 38 to 70); the observed shelf
  is flat at about 95 m. The deposits above D30 thin seaward (61 → 37 m)
  where they should thicken (65 → 106 m). The shelf break sits 14 km too
  far out and too deep.
- **Why:** the dispersion law has no wave base that keeps the shelf at a
  set depth. The paper's law has one (its maximum erosion of 2500 m/Myr
  and the storm-wave base). A shelf that stays flat while the margin
  tilts needs that.
- **Sequences:** the sequences form at each glacial, and the youngest are
  the thickest (S4 10 m, S5 20 m mean on km 38-70). They are 2-5 times
  thinner than observed because the shelf passes the sediment on to the
  slope.
- **Supply:** the paper's 6 km3/Myr per km starves the margin.
  A_250_paperflux leaves only 71 m in PRGL1-4. The section volumes need
  about five times that.
- **Subsidence:** 525 m/Myr (tests 3-5) drowns the shelf, with the floor
  at 134-274 m. It thickens the deposits above D30 to about 105 m
  everywhere but leaves the slope starved. The paper's choice of 250 m/Myr
  for test 6 is borne out.
- **Glacial supply:** three times the supply in glacials barely changes
  the totals (A_250_glacial). What the shelf keeps is set by the
  dispersion, not by the timing of the supply.

## Wave base (SedArch v2)

The runs above lack a wave base: diffusion alone makes the shelf a ramp.
Version 2 adds `wave_base`, `wave_erosion_rate` and `shoreface_length` to
`[[dispersion]]`, all off by default. With them, the sea floor shallower
than the base is eroded down to it, and the sediment that does not fit
below the base passes seaward. Two runs repeat A_250 with them:
- **Kept from A_250:** the same level curve and supply.
- **From the paper:** the erosion cap of 2.5 m/ka (2500 m/Myr, test 6).
- **From Table 5:** the base is reached 5 km from the shoreline.
- **Base depth:** the storm wave base (about 50 m) or the fair-weather wave
  base (about 20 m).

| measure | observed | A_250 | A_250_wavebase (50 m) | 20 m, A_250 curve | A_250_wavebase20 (20 m, recalibrated) |
|---|---|---|---|---|---|
| PRGL1-4 sea floor (m) | 298.5 | 304 | 188 | 278 | 299 |
| PRGL1-4 deposit, 530 kyr (m) | 301 | 295 | 411 | 321 | 300 |
| sea floor km 38 / 48 / 58 / 68 (m) | 96 / 94 / 96 / 100 | 85 / 121 / 154 / 192 | 154 / 165 / 172 / 177 | 101 / 128 / 150 / 178 | 93 / 123 / 141 / 158 |
| above D30, km 38 / 48 / 58 / 66 (m) | 65 / 79 / 88 / 106 | 61 / 52 / 45 / 37 | 36 / 44 / 58 / 75 | 64 / 93 / 86 / 74 | 72 / 99 / 95 / 91 |
| shelf break | km 69.5, 110-120 m | km 83.5, 274 m | km 93, 216 m | km 85, 268 m | km 81.5, 221 m |
| mean thickness S2 / S3 / S4 / S5, km 38-70 (m) | thickest 21 / 39 / 62 / 58 ms | see above | 13 / 9 / 0 / 25 | 32 / 17 / 7 / 20 | 30 / 22 / 8 / 26 |
| S3 / S4 / S5 lowstand shoreline today (m) | PII tops 141 / 129 / 98 | 138 / 154 / 137 | 137 / 147 / 147 | 144 / 163 / 142 | 145 / 164 / 142 |

All four earlier runs are byte-identical with and without the new code.

**50 m base.** The shelf becomes nearly flat (154 → 177 m from km 38 to
68), but about 60 m too deep. As sea level falls to its lowstands, waves
plane the shelf to about 50 m below the lowstand sea, and the eroded
sediment overfeeds the slope (PRGL1-4 411 m against 301 m). The paper's
erosion cap is not small enough to stop this.

**20 m base.** This gives the best balance so far:
- the deposits above D30 now thicken seaward from km 38 to 48 (64 → 93 m;
  observed 65 → 79 m);
- they fit at km 38 and 58 (64 and 86 m against 65 and 88 m);
- the borehole stays close (278 m floor against 298.5 m, 321 m deposit
  against 301 m);
- the S3 lowstand shoreline lies at 144 m against 141 m.

Still wrong with the 20 m base:
- the outer shelf still deepens to 178 m at km 68, against 100 m observed;
- the shelf break stays at km 85, 268 m;
- the borehole's age split is off: 200-300 ka is 124 m against 35 m, and
  400-530 ka is 12 m against 102 m;
- the deposits above D30 thin again beyond km 48 (74 m at km 66 against
  106 m).

**Recalibrated level curve (A_250_wavebase20).** 12 candidate curves were
run with the 20 m base: full strength down to -90, -60, -50, -40, -30 or
-20 m, with different fall-offs below, and dispersion factors 150, 200 and
300. Each was scored on:
- the shelf depth from km 38 to 68;
- the deposits above D30;
- the PRGL1-4 floor and deposit;
- the position of the shelf break.

The best curve keeps full strength down to -50 m, then falls to 0.5 at
-90 m, 0.2 at -130 m and 0.05 at -170 m (`curves/disp_level_wavebase20.toml`;
the other scenarios keep `curves/disp_level.toml`). Its misfit score is 5.2,
against 8.0 for the A_250 curve. The fit is flat around it: the
neighbouring curves score 5.4-6.1.

With it:
- PRGL1-4 is matched: floor 299 m against 298.5 m, deposit 300 m against
  301 m;
- the inner shelf is right: 93 m at km 38 against 96 m;
- the deposits above D30 are within 7-20 m of the observed values at
  km 38-58. They thicken seaward to km 48, as observed, but then thin to
  91 m at km 66 against 106 m;
- the S3 lowstand shoreline lies at 145 m against 141 m.

What no level curve fixes:
- the outer shelf still deepens seaward, to 158 m at km 68 against 100 m;
- the shelf break stays at km 81.5 and 221 m, against km 69.5 and 110-120 m;
- the borehole's age split is still off: too much at 100-300 ka (220 m
  against 92 m) and too little at 400-530 ka (12 m against 102 m).

Within this case's set-up, diffusion with a single wave base does not keep
the outer shelf flat and shallow while still feeding the slope.

## Files

- `make_case.py`: builds the four runs, `maps/` and `curves/`.
- `compare_case.py`: the tables above and `comparison_all.png`.
- `data/`: the sea-level curve and the PRGL1-4 age model and fine sand.
- `<run>/output/result.gridb` is not in the repository (over 50 MB); `python case_studies/gulf_of_lions_500ka/run_case.py` rebuilds and reruns the case.
