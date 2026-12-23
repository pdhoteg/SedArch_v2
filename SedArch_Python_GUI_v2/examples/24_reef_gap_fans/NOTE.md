# Reef gap fans: fringing reef cut by fan deltas

**Setting.** Arid coast with a steep range, a gravelly piedmont and a shallow reef platform along the shore; two catchments in the range shed sheet floods that build fan deltas at y = 2.5 and 7.5 km; carbonate grows on the platform where the water is clear, less where the fans bring in sediment.

**Nearest analog.** Fringing reefs of the Gulf of Aqaba between Eilat and Nuweiba, with gaps at the wadi fan deltas.

**What to check.** Fan deltas building out at y = 2.5 and 7.5 km, with turbid water off them (TURBIDITY_MAP about 0.01-0.02 m/ka, against less than 0.001 m/ka off the rest of the coast); a fringing reef 30-40 m thick growing to sea level on the platform between and beyond the fans, and a reef gap about 2 km wide opposite each fan, filled by fan-delta sand and gravel. In the first step the reworking of the initial shore makes the water turbid all along the coast, so the reef starts in the second step.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/24_reef_gap_fans/run.toml
```

The result is written to `examples/24_reef_gap_fans/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 24_reef_gap_fans` prints the measures to compare with the analog.
