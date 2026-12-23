# Thrust stack: imbricates carry their hanging wall over the basin fill

**Setting.** Deltas fill a basin for 100 ka; then two emergent thrusts (dip 30, 10 m/ka) break forward one after the other (thrust sequence by slip: 600 m on the western one, then the eastern one); each carries its hanging wall east over the footwall (stack_thrusts), so the basin fill in front of it is overridden and buried under the sheet: a repeated section, summed in FAULT_BURIED.

**Nearest analog.** imbricate thrust stacks with repeated sections, such as the foothills of the Canadian Rockies and the Moine thrust belt (Scotland), at a small scale.

**What to check.** The log lists the thrust sequence and reports when the eastern thrust takes the slip (after 600 m on the western one, at 160 ka). Each sheet moves east over its footwall by its heave: FAULT_BURIED shows a strip east of each trace where the basin fill of the footwall now lies under the sheet, about 0.5 km wide and 3-26 m thick (thicker towards the basin) at x = 6 km, about 0.3 km wide and 10-20 m thick at x = 9 km, about 0.13 km3 in all (structure_analysis.py). Without stack_thrusts the sheet stops at the trace and the overridden columns are lost.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/39_thrust_stack_repeat/run.toml
```

The result is written to `examples/39_thrust_stack_repeat/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 39_thrust_stack_repeat` prints the measures to compare with the analog.
