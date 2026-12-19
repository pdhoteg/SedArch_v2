# Ooid ramp: carbonate ramp without a rim

**Setting.** Carbonate growth by depth and wave energy, dispersion.

**Nearest analog.** Trucial Coast ramp, Abu Dhabi (Persian Gulf).

**What to check.** Gentle seaward-dipping carbonate wedge, thickest in the top 10 m (shoal belt), no slope break, grading to thin mud offshore.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/08_ooid_ramp/run.toml
```

The result is written to `examples/08_ooid_ramp/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 08_ooid_ramp` prints the measures to compare with the analog.
