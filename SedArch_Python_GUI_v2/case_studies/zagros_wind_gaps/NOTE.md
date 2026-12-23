# Zagros wind gaps — rivers against a growing anticline

Reference: Collignon M., Yamato P., Castelltort S., Kaus B.J.P. (2016).
Modeling of wind gap formation and development of sedimentary basins during
fold growth: application to the Zagros Fold Belt, Iran. Earth Surface
Processes and Landforms 41, 1521-1535. doi:10.1002/esp.3921

## What the paper shows

An antecedent drainage flows down a 400 m regional slope across a
growing anticline. The fold's uplift rate qf (0.4-2 mm/yr) and the
incision ratio R decide the drainage. R compares the erodibility of the
upper 100 m layer with the rock below.

The paper finds three modes:
- **transverse:** the rivers keep cutting through the fold;
- **intermediate:** some are defeated and leave wind gaps on the crest;
- **parallel:** the rivers are deflected round the fold tips, and a basin
  more than 50 m thick fills behind the fold.

Fig. 5A maps these modes over qf and R:
- slow folds (qf < 0.8 mm/yr) with R near 1 stay transverse;
- R > 20 with qf 1-2 mm/yr gives parallel drainage and basins;
- a soft core under a resistant cap (R < 1) gives intermediate drainage
  up to 2 mm/yr.

## Set-up (`make_case.py`)

- **Grid and time:** 100 × 50 km, 500 m cells; 200 steps of 10 kyr (2 Myr).
- **Initial surface:** falls from 400 m (y = 50 km) to the shore at
  y = 2 km, with 5 m of roughness. A shallow sea (−5 m) along y = 0
  takes the water and sediment out.
- **Fold:** one anticline at (50, 25) km, 15 km wavelength and 80 km long
  (Gaussian across, tapering to the tips). It is set as a `[[tectonics]]`
  uplift map rising at qf on the crest.
- **Rock layers:** the upper 100 m is a `[[bedrock_unit]]` with
  erodibility multiplier R; the rock below has erodibility K. R = 1, 20 or
  0.05; for R = 0.05 the soft rock lies below the resistant cap.
- **Rivers:** stream power with m = 0.5, n = 1, rain 0.3 m/yr, and K = 60
  m/ka per (m3/s)^0.5 for the resistant rock. The paper uses a
  sediment-flux law with m = 2, so its c cannot be carried over. K is set
  so that a river of resistant rock about keeps pace with the 0.8 mm/yr
  limit. Hillslope diffusion is 3 m2/ka.
- **Transport capacity:** 1e9 m3 per (m3/s) at unit slope per ka, so the
  rivers carry what they cut. With 1e7 the rivers dropped their load at
  the fold and dammed themselves: every run went parallel at 0 %.

Runs: qf 0.4 / 0.8 or 1.0 / 2.0 mm/yr × R 1 / 20 / 0.05 (nine runs,
named `Q<qf×10>_R<R>`).

## Measures (`compare_case.py`)

- **Drainage:** D8 flow over the pit-filled topography. The topography of
  a step is `abs_top`, the surface plus the uplift summed so far.
- **Share:** the share of the area upstream of the fold whose water
  crosses the fold axis between the tips. Transverse means 50 % or more,
  parallel 10 % or less, intermediate in between.
- **Wind gaps:** crossings with a river at 200 ka and none at 1 Ma.
- **Basin:** the deposit behind the fold: the elevation gain less the
  fold uplift.

## Results

| run | share at 200 ka / 1 Ma / 2 Ma | mode at 1 Ma | wind gaps by 1 Ma | basin at 1 Ma, most / mean (m) | basin at 2 Ma, most (m) | paper (Fig. 5A) |
|---|---|---|---|---|---|---|
| Q04_R1 | 60 / 57 / 32 % | transverse | 8 | 18 / 6 | 56 | transverse |
| Q04_R20 | 60 / 43 / 29 % | intermediate | 13 | 19 / 6 | 59 | transverse/intermediate |
| Q04_R005 | 59 / 56 / 33 % | transverse | 8 | 16 / 6 | 56 | transverse |
| Q08_R1 | 56 / 1 / 0 % | parallel | 8 | 71 / 25 | 170 | transverse/intermediate |
| Q10_R20 | 56 / 0 / 0 % | parallel | 6 | 96 / 34 | 216 | parallel |
| Q10_R005 | 56 / 0 / 0 % | parallel | 6 | 96 / 33 | 219 | intermediate |
| Q20_R1 | 33 / 0 / 0 % | parallel | 1 | 195 / 68 | 429 | intermediate/parallel |
| Q20_R20 | 59 / 0 / 0 % | parallel | 2 | 195 / 68 | 428 | parallel |
| Q20_R005 | 52 / 0 / 0 % | parallel | 2 | 195 / 67 | 428 | intermediate |

Six of the nine runs fall in the paper's class (or one of its two):
- all three at 0.4 mm/yr;
- 1 and 2 mm/yr with R = 20;
- 2 mm/yr with R = 1.

The three misses are all too parallel:
- 0.8 mm/yr with R = 1;
- 1 and 2 mm/yr with the soft core (R = 0.05).

**Doubling the erodibility does not fix this.** K = 120 was tried on five
runs in a scratch test:
- Q08_R1 became intermediate (37 %), a match;
- Q04_R1 slipped to intermediate (48 %);
- the soft-core runs stayed parallel.

So K = 60 is kept.

## What the case shows

- **The sequence is reproduced.** The early drainage is transverse
  everywhere: about 56-60 % of the upstream area crosses the fold at
  200 ka. The rivers are then defeated one by one, leaving wind gaps on
  the crest (6-13 by 1 Ma). They are deflected round the fold tips, and
  a basin fills behind the fold. That is the paper's sequence: transverse,
  then wind gaps, then parallel with a piggy-back basin.
- **The fold's uplift rate controls the outcome.** The basin depends on
  qf only: about 18, 71, 96 and 195 m at 1 Ma for qf 0.4, 0.8, 1.0 and
  2.0. It barely depends on R. Slow folds keep their rivers to 1 Ma and
  lose about half of them by 2 Ma.
- **The rock contrast matters much less than in the paper.**
  - R = 20 hastens the defeat at 0.4 mm/yr (43 % at 1 Ma against 57 %).
  - A soft core never lets the rivers back through.
- **Why the soft core makes no difference here:** in the paper, once a
  river breaches the resistant cap, the soft core lets it cut down fast
  and keep its course. Here the river is already dammed while it crosses
  the cap. With n = 1 and m = 0.5, the extra erodibility of the core
  cannot win back a course that has been abandoned: the water no longer
  reaches the notch.
- **The river law:** SedArch's detachment-limited stream power (m = 0.5,
  n = 1) is not the paper's sediment-flux law (m = 2). With m = 2, a
  large river cuts far faster than a small one, so the main rivers hold
  their course while the small ones are defeated. That keeps the
  intermediate mode alive at high qf. With m = 0.5 the rivers are more
  alike, and they are all defeated together.

## Files

- `make_case.py`: builds the nine runs and `maps/` (initial surface, fold,
  layer base).
- `compare_case.py`: the tables above, `comparison.png` per run and
  `comparison_all.png`.
- `<run>/output/result.gridb` is not in the repository (over 50 MB); `python case_studies/zagros_wind_gaps/run_case.py` rebuilds and reruns the case.
