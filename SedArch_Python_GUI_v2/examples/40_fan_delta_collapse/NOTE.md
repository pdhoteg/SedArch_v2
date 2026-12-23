# Fan-delta collapse: slumps, debris lobes and turbidites

**Setting.** Sheet floods from a steep range build a fan delta over a steep coast into a basin 300 m deep; the front fails where it is steeper than its critical angle (30 degrees for gravel, 20 for sand, 8 for mud); the failed mass runs out as debris flows that stop on ground gentler than 2 degrees, and the mud runs on as turbidity currents down to 0.3 degrees.

**Nearest analog.** Fan deltas of the Gulf of Corinth (Greece), whose fronts fail in slumps that feed debris lobes and turbidites on the basin floor.

**What to check.** The fan delta builds out as in sheetflood_fan_delta, but its front does not stay steep: about 0.065 km3 fails in 100 ka (SLOPE_FAILURE_MAP, the budget row "slope failure"), most of it (0.041 km3) opposite the fan at y = 3-7 km, the rest from the upper slope on either side. Scars up to about 50 m deep at the top of the slope (x = 5-6 km) feed debris lobes up to about 19 m thick at its toe (x = 7-8 km); turbidites (0.009 km3 of mud) form a thin sheet beyond them, out to about 9 km. The front is gentler than without failure: slopes of 7.5 degrees on average and at most about 9 degrees, against up to 12 degrees in the same run without [slope_failure]. The failed volume per step grows as the fan delta reaches the slope.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/40_fan_delta_collapse/run.toml
```

The result is written to `examples/40_fan_delta_collapse/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 40_fan_delta_collapse` prints the measures to compare with the analog.
