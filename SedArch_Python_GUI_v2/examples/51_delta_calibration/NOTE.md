# Delta calibration: recovering supply, subsidence and sea level

**Setting.** A twin experiment on the base run of example 50: the run with sand supply 0.7 m3/s, subsidence factor -0.3 and sea level -6 m at 100 ka (the truth, made by make_examples.py --truth) gives the observations: the sand fraction of the deposit, the shoreline, an isopach map and the map of the top surface (a seismic horizon); an ensemble file with method calibrate (Nelder-Mead simplex) starts from 0.3 m3/s, -0.1 and +10 m and searches the three values that fit them best.

**Nearest analog.** Calibration of stratigraphic forward models to wells and seismic horizons (inversion of supply, accommodation and sea level); twin experiments test that the values can be recovered.

**What to check.** members.csv holds the values, measures and misfit of each run in the order run (stage: start, reflect, expand, contract_out, contract_in, shrink), best.csv the best member. From 0.3 m3/s, -0.1 and +10 m (misfit 46) the search stops after 19 iterations and 86 runs (simplex below 0.02 of each range) at sand supply 0.60 m3/s, subsidence -0.316 and sea level -6.4 m (truth 0.7, -0.3 and -6), misfit 0.58: the sand fraction (0.279 against 0.281) and the shoreline (3.80 against 3.86 km) fit within their sigma, the maps to 2.9 m (isopach) and 3.1 m (top) RMS. The maps cannot fit closer: the lobes of the delta move with any change of the values, so the map misfit is about 2.5-4 m away from the truth itself (0.4 m at the truth: the isopach is the thickness between the surfaces of the result, the measure the deposit in the columns, which differ where the upland is eroded); point measures (sand at one well) jump from run to run for the same reason and are not used as targets. Sand fraction pins the supply, the top surface the subsidence, the shoreline then the sea level. About 100 s with 4 runs at a time.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch --ensemble examples/51_delta_calibration/ensemble.toml
```

The members are written to `examples/51_delta_calibration/output/ensemble/` (`members.csv`, `sensitivity.csv`). `python examples/check_examples.py 51_delta_calibration` prints the measures to compare with the analog.
