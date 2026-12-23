# Gullied slope: erosive slope channels and aprons

**Setting.** Four line-sourced turbidity currents on a steep slope.

**Nearest analog.** Niger Delta and US Atlantic (New Jersey) continental slopes.

**What to check.** Several straight, slope-perpendicular gullies cut into the upper slope, coalescing aprons at the base of slope, mud drape between channels.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/14_gullied_slope/run.toml
```

The result is written to `examples/14_gullied_slope/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 14_gullied_slope` prints the measures to compare with the analog.
