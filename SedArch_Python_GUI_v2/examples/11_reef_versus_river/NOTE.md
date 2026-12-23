# Reef versus river: mixed carbonate-siliciclastic shelf

**Setting.** River in the south, reef growth suppressed in its turbid plume (growth map).

**Nearest analog.** Central Great Barrier Reef shelf (Burdekin River), Australia.

**What to check.** Clastic wedge in the south, carbonate in clear water to the north, a reef at the shelf break, interfingering at the clastic-carbonate boundary.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/11_reef_versus_river/run.toml
```

The result is written to `examples/11_reef_versus_river/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 11_reef_versus_river` prints the measures to compare with the analog.
