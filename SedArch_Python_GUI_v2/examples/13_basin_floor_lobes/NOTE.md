# Basin-floor lobes: sand-rich turbidite fan

**Setting.** Turbidity currents from a shelf-edge canyon, one event per ka.

**Nearest analog.** Navy Fan, California Borderland (small, sand-rich).

**What to check.** Canyon-mouth channel splitting into stacked lobes on the basin floor, sand in the lobes fining to mud at the fringe, fan radius several km.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/13_basin_floor_lobes/run.toml
```

The result is written to `examples/13_basin_floor_lobes/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 13_basin_floor_lobes` prints the measures to compare with the analog.
