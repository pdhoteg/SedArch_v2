# Sendai Plain, 2011 Tohoku-oki tsunami

Sand sheets on six shore-normal transects (A, B, E, I long and low-lying;
F, S short) with the high-energy event module. Sources, inputs and
assumptions are listed at the top of `run_sendai.py`:

- Abe et al. 2012, Sedimentary Geology 282, 142-150,
  doi:10.1016/j.sedgeo.2012.05.004 (Table 1: inundation, elevation at the
  limit, measured sand limits);
- Naruse and Abe 2017, JGR Earth Surface, doi:10.1002/2017JF004226
  (6.5 m T.P. at the coastal forest, erosion to 2 m, grain classes and
  inverted suspended load);
- Froude 0.6 from Horikawa et al. 2012 (quoted by Abe et al. 2012).

Assumed: uniform plain slope, shoreface 1:60. Calibrated: source thickness
(1.81 m over the shoreface shallower than 2 m) so that the thickest sand on
B is 34 cm; the other transects are predictions.

## Run

    python case_studies/sendai_plain/run_sendai.py

It writes the run files and results to `runs/` (not kept) and prints the
comparison; `sendai_run.log` and `sendai_results.csv` are its output.

## Result (sand >= 0.5 cm, landward limit as % of inundation)

| Transect | A | B | E | I | F | S |
|---|---|---|---|---|---|---|
| model | 55 | 55 | 66 | 58 | 92 | 86 |
| measured | 57 | 75 | 76 | 68 | 98 | 97 |

- Transect B: flow 4.2-3.6 m/s at 1.0-1.8 km (aerial video mean 4.2 m/s,
  Naruse and Abe inversion 4.15 m/s).
- The model sheet thins inland faster than the measured one: 0.5 cm is
  reached at 2.2 km on B against 3.0 km measured; sand of any thickness
  reaches 81-98 % of the inundation against 97-99 % (the measured limit
  includes mud).
- Sensitivity on B (in the log): the shore water level and the source
  move the 0.5 cm limit most (1.6 km at 4 m, 2.5 km at 8 m or a doubled
  source).

## Kept outputs

`run_sendai.py` keeps the final runs of the six transects in `output/`
(`<transect>.toml`, `.grid` and `.gridb`), all at the calibrated source of
1.8132 m. It also writes:
- `output/profiles.csv`: the sheet along each transect, with columns
  transect, x_m (distance from the shore), thickness_m and
  mean_diameter_um;
- `output/preservation_B.csv`: the preservation tool on transect B. With
  mixing depths of 2, 5 and 10 cm, the sheet stays recognisable to 41 %,
  30 % and 21 % of the 4010 m inundation.
