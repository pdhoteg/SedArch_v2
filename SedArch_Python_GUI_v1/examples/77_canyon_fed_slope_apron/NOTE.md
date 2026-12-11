# Canyon-fed slope apron

**Setting.** A mountain front rising at 1 m/ka sheds its load over a 4 km shelf cut by a canyon onto a slope of 0.07 and a basin floor; where the river load is denser than 1 kg/m3 the river plunges (a hyperpycnal flow) and the load runs down the sea floor to the foot of the slope (bypass slope 0.01) before it spreads; the slope fails where it is too steep ([slope_failure]); 1 Ma in 10 ka steps.

**Nearest analog.** hyperpycnal flows and slope aprons fed by small mountainous rivers (Mulder and Syvitski 1995; Mulder et al. 2003).

**What to check.** The log ends with the landform-dynamics totals: the rivers erode 571.5 km3 from the rising land and bring all of it to the sea; hyperpycnal flows carry 511.1 km3 of it down the sea floor, and slope failure moves 117.9 km3 in 507 node failures, 47.2 km3 of it on as turbidity currents. check_examples.py prints the deposit on the shelf, the slope and the basin floor (zones from the first surface; the slope is the sea floor steeper than half its 95th-percentile gradient) and draws slope.png (the deposit and a section along the canyon). The shelf keeps only 11.1 km3 (mean 56 m): the flows bypass it. The slope takes 423.4 km3 (mean 403 m) and the shoreline advances 8.9 km; the basin floor 137.4 km3, 109.3 km3 of it within 10 km of the foot of the slope (mean 219 m, up to 808 m): the apron. Without plunging (plunging_concentration = 0, the same run otherwise), the river load spreads from the mouths, the slope takes 434.3 km3 and fails much more often (183.3 km3 in 4788 failures), the apron near the foot gets 74.8 km3 (mean 150 m, at most 310 m) and more of the load goes on beyond 10 km (51.7 km3 against 28.1 km3).

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/77_canyon_fed_slope_apron/run.toml
```

The result is written to `examples/77_canyon_fed_slope_apron/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 77_canyon_fed_slope_apron` prints the measures to compare with the analog.
