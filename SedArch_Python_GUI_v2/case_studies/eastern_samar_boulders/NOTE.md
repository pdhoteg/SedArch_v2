# Eastern Samar boulders (Typhoon Haiyan, 2013)

Source: May S M, Engel M, Brill D, Cuadra C, Lagmay A M F, Santiago J,
Suarez J K, Reyes M, Brückner H (2015). Block and boulder transport in
Eastern Samar (Philippines) during Supertyphoon Haiyan. Earth Surface
Dynamics 3, 543-558. doi:10.5194/esurf-3-543-2015 (open access).

Site ESA near Hernani: a rocky limestone coast with a Holocene fringing reef
and a Pleistocene platform with a cliff about 2 m high. The storm moved
limestone boulders of up to about 180 t inland and up the platform.

## Run

    python -m sedarch.highEnergyEvents case_studies/eastern_samar_boulders/inverse.toml case_studies/eastern_samar_boulders/output/inverse.csv

Inputs, all from the paper: axes a, b, c and the drag coefficient of each
boulder (Table 2; from the Corey shape factor), limestone 2400 kg/m3, sea
water 1020 kg/m3, their case 1 coefficients (lift 0.178, friction 0.7),
and their sensitivity values: lift 0.05 and friction 1.02 (their largest
static friction).

`case_table = true` also writes `output/inverse_cases.csv`. It has one row
per boulder for each of: case 1, friction 1.02, and lift 0.05. Each row
gives:
- the sliding, rolling and lifting speeds;
- the speed that moves the boulder, and how it moves (mode);
- the rolling speed of the block once free (for the quarried ESA 5);
- the Nott (2003) speed.

## Result against the paper (m/s)

| Boulder | Mode | Module | May et al. 2015 |
|---|---|---|---|
| ESA 1 | overturning (rolling) | 6.66 | 6.7 |
| ESA 5 | overturning (rolling) | 8.17 | 8.2 |
| ESA 5 joint bounded | lifting | 15.92 | more than 16 |
| ESA 7 | sliding | 7.55 | 7.6 |
| ESA 7 | rolling | 8.90 | 8.9 |
| ESA 9 | sliding | 7.32 | 7.4 |
| ESA 9 | overturning (rolling) | 9.52 | 9.55 (Fig. 7; 9.6 in the text) |

All within 0.08 m/s (validation/high_energy_benchmarks.py, check 5).

- The overturned boulders (ESA 1, 5, 7, 8) need 6.7-8.9 m/s. ESA 9 slid
  (7.3 m/s) and did not overturn (below 9.5 m/s). Together, as May et al.
  conclude, the flow at the site reached about 8.9-9.5 m/s.
- ESA 8 is not given a speed in the paper; the module gives sliding 6.24,
  overturning 8.46 m/s, inside the same range.
- Flow speeds the paper compares with: a depth-averaged wave model gives
  less than 1.5 m/s at the site; video from Hernani shows up to 6 m/s. The
  boulders need more than either, which May et al. explain by infragravity
  waves (surf beat) over the reef.
- Flow depth for the 8.9 m/s overturning speed: 8.1 m at Froude 1 (the
  paper reports up to 6 m onshore flow depth and about 11 m run-up).

## Sensitivity (output/inverse_cases.csv)

- Friction 1.02 instead of 0.7:
  - sliding speeds rise by 0.8-1.3 m/s;
  - rolling and lifting do not change;
  - all the free boulders still slide first.
- Lift 0.05 instead of 0.178:
  - rolling speeds rise by 0.6-1.0 m/s;
  - sliding speeds rise by 0.2-0.4 m/s;
  - the joint-bounded ESA 5 needs 30.04 m/s to be lifted, and the freed
    block then rolls at 9.08 m/s (8.17 m/s in case 1).
- The Nott (2003) speeds are 0.1-0.8 m/s above the Nandasena et al. (2011)
  rolling speeds of the free boulders. For the joint-bounded ESA 5 they are
  17.27 m/s (case 1) and 32.59 m/s (lift 0.05).

## Differences from the paper

- With lift 0.05 the joint-bounded ESA 5 needs 30 m/s here; the paper gives
  about 20 m/s. The lifting equation scales with 1/sqrt(lift), so 0.05
  should raise 15.9 m/s by a factor of 1.89; the paper's value cannot be
  reproduced from the equation it prints.
- Table 2 gives 121.5 m3 for ESA 9, but its axes give 141.75 m3. The
  thresholds use the axes only, so this does not change the result.
