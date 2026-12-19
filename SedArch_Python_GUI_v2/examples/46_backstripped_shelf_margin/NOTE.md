# Backstripped shelf margin: tectonic subsidence recovered from the deposits

**Setting.** Muddy delta on a margin that sinks basinward (0 to 0.2 m/ka) and sinks further under its own load (local isostasy), its muds compacting, with two 30 m sea-level cycles; after the run the deposits are backstripped.

**Nearest analog.** backstripping of passive-margin wells, US Atlantic margin (COST B-2) and North Sea.

**What to check.** The margin sinks 0 to 40 m in 200 ka (0.2 m/ka x the ramp from x = 2 to 14 km); backstripping gives it as the water-loaded subsidence, rho_m / (rho_m - rho_w) = 1.45 times more: 0 to 58 m. Over the 90 km2 under the sea all run long (x > 6 km) BACKSTRIP_SUBSIDENCE at the end is within 0.9 m RMS of that (95 % within 1.5 m; max 58.3 against 58.1 m), and within 0.4 to 1.1 m RMS at every step, the most when sea level changes fastest (the plate takes the water load a step late). In the west the river cuts its valley into the upland (0.46 km3 eroded) and the plate rises up to 38 m under it (FLEX_DEFLECTION); the deposits do not record that, and the backstrip there is up to about 48 m off. The deposit (up to 28 m, 71 % mud) compacts: horizons sink by up to 1.5 m; where the sea floor only built up, the deposit of the first 100 ka was up to 0.9 m (12 %) thicker at 100 ka than now, and BACKSTRIP_THICKNESS gives its thickness then within 0.3 m.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/46_backstripped_shelf_margin/run.toml
```

The result is written to `examples/46_backstripped_shelf_margin/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 46_backstripped_shelf_margin` prints the measures to compare with the analog.
