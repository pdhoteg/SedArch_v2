# Windward rim: rimmed carbonate shelf with a reef margin

**Setting.** Growth favoured by waves at the shelf edge, slow sea-level rise.

**Nearest analog.** Belize barrier reef / Great Bahama Bank margin.

**What to check.** Reef rim at the shelf break grows faster than the lagoon, a few m to tens of m of relief, steep foreslope with debris, quieter lagoon behind.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/09_windward_rim/run.toml
```

The result is written to `examples/09_windward_rim/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 09_windward_rim` prints the measures to compare with the analog.
