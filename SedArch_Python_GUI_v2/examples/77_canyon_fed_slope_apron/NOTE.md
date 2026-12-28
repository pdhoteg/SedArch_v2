# Canyon-fed slope apron

**Setting.** A mountain front rising at 1 m/ka sheds its load over a 4 km shelf cut by a canyon onto a slope of 0.07 and a basin floor; where the river load is denser than 1 kg/m3 the river plunges (a hyperpycnal flow) and the load runs down the sea floor to the foot of the slope (bypass slope 0.01) before it spreads; the slope can fail where it is too steep ([slope_failure]); 1 Ma in 10 ka steps of 128 parts.

**Nearest analog.** hyperpycnal flows and slope aprons fed by small mountainous rivers (Mulder and Syvitski 1995; Mulder et al. 2003).

**What to check.** The log ends with the landform-dynamics totals: the rivers erode 574 km3 from the rising land and bring all of it to the sea; hyperpycnal flows carry 517 km3 of it down the sea floor. check_examples.py prints the deposit on the shelf, the slope and the basin floor (zones from the first surface; the slope is the sea floor steeper than half its 95th-percentile gradient) and draws slope.png (the deposit and a section along the canyon). The shelf keeps only 11 km3 (mean 56 m) and the slope 133 km3 (mean 126 m, most of it at the shelf edge and at the foot; its middle stays almost bare, 1-4 m): the flows bypass them. The basin floor takes 430 km3: the apron, thickest at the foot of the slope (mean 371 m over the first 10 km, at most 444 m) and thinning seaward to about 90 m at the closed edge of the grid. The shoreline advances 5 km. The slope stays gentler than its critical angle and does not fail. Without plunging (plunging_concentration = 0, the same run otherwise), the river load spreads from the mouths, the slope takes 411 km3, oversteepens and fails (222 km3 in 5817 node failures), and the first 10 km of the basin floor get 89 km3 instead of 186 km3. The step is split into 128 parts (substeps) because each part lays its plunging load in one place: with one part the load makes piles up to 800 m thick that then fail (118 km3), and both change with the step (118, 73 and 10 km3 for steps of 10, 5 and 2.5 ka). With parts of 0.08 ka, steps of 5, 10 and 20 ka give the same apron within 1 %; with parts of 0.04 ka its first 10 km get 3 % less and the sea floor beyond 5 % more.

Run (from `SedArch_Python_GUI_v2`):

```bash
python -m sedarch examples/77_canyon_fed_slope_apron/run.toml
```

The result is written to `examples/77_canyon_fed_slope_apron/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 77_canyon_fed_slope_apron` prints the measures to compare with the analog.
