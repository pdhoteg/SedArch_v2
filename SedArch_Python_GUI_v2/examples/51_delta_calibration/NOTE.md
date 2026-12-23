# Delta calibration: recovering supply, subsidence and sea level

**Setting.** A twin experiment on the base run of example 50: the run with sand supply 3.44e-05 m3/s, subsidence factor -0.3 and sea level -6 m at 100 ka (the truth, made by make_examples.py --truth) gives the observations: the sand fraction of the deposit, the shoreline, an isopach map and the map of the top surface (a seismic horizon); an ensemble file with method calibrate (Nelder-Mead simplex) starts from 1.47e-05 m3/s, -0.1 and +10 m and searches the three values that fit them best.

**Nearest analog.** Calibration of stratigraphic forward models to wells and seismic horizons (inversion of supply, accommodation and sea level); twin experiments test that the values can be recovered.

**What to check.** members.csv holds the values, measures and misfit of each run in the order run (stage: start, reflect, expand, contract_out, contract_in, shrink), best.csv the best member. From 1.47e-05 m3/s, -0.1 and +10 m (misfit 113) the search stops after 22 iterations and 91 runs (simplex below 0.02 of each range) at sand supply 3.45e-05 m3/s, subsidence -0.301 and sea level -5.4 m (truth 3.44e-05, -0.3 and -6), misfit 0.035: the sand fraction (0.289 against 0.288) and the shoreline (4.70 against 4.67 km) fit within their sigma, the maps to 0.69 m (isopach) and 0.69 m (top) RMS. The lobes of the delta move with any change of the values, so the maps do not fit exactly away from the truth; point measures (sand at one well) jump from run to run for the same reason and are not used as targets. Sand fraction pins the supply, the top surface the subsidence, the shoreline then the sea level. About 14 min with 4 runs at a time.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch --ensemble examples/51_delta_calibration/ensemble.toml
```

The members are written to `examples/51_delta_calibration/output/ensemble/` (`members.csv`, `sensitivity.csv`). `python examples/check_examples.py 51_delta_calibration` prints the measures to compare with the analog.
