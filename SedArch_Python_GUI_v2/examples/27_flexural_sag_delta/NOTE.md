# Flexural sag delta: a shelf-edge delta loading a cooling rift margin

**Setting.** River delta building over a passive margin 2 Myr after rifting: the stretched lithosphere cools and sinks (stretching factor 1.2 in the west to 2.2 in the east), and a thin elastic plate (Te 1 km) bends under the deposit and the water filling the space.

**Nearest analog.** post-rift deltas of the Nile and Niger margins, whose thick deltaic wedges are carried by flexural and thermal subsidence.

**What to check.** Thermal subsidence grows eastward with the stretching, from about 1.3 m in the west to about 4.7 m over the most stretched area (x = 12 km) in 200 ka (summary: thermal subsidence at the end). The plate bends down under the shelf-edge wedge (up to about 22 m thick) by up to about 1.9 m, over a band wider than the wedge, and rises by up to about 1.3 m under the eroded upland in the west (summary: flexural deflection at the end, positive down). Together they lower the margin by up to about 6.6 m (TECTONICS is minus the sum of FLEX_DEFLECTION and THERMAL_SUBS). The river channels cross the sinking shelf and build the wedge on the slope (about 0.53 km3); the shoreline steps about 0.4 km back.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/27_flexural_sag_delta/run.toml
```

The result is written to `examples/27_flexural_sag_delta/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 27_flexural_sag_delta` prints the measures to compare with the analog.
