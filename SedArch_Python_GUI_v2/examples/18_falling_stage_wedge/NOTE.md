# Falling-stage wedge: forced regression

**Setting.** Sea level falls 70 m in 100 ka.

**Nearest analog.** Late Pleistocene forced-regressive wedges, Rhone shelf (Gulf of Lions).

**What to check.** Shoreline steps basinward and downward, offlapping thin sandy wedges, top truncated by subaerial erosion, rivers incise the abandoned shelf.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/18_falling_stage_wedge/run.toml
```

The result is written to `examples/18_falling_stage_wedge/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 18_falling_stage_wedge` prints the measures to compare with the analog.
