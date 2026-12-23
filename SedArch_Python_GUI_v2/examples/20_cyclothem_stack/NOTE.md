# Cyclothem stack: highstand and lowstand cycles

**Setting.** Two full 60 m sea-level cycles on a slow rise.

**Nearest analog.** Late Pleistocene shelf-margin deltas of the Gulf of Mexico (Lagniappe delta).

**What to check.** Alternating highstand deltas on the shelf and lowstand wedges at the shelf edge, transgressive mud between them, stacked sequences.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/20_cyclothem_stack/run.toml
```

The result is written to `examples/20_cyclothem_stack/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 20_cyclothem_stack` prints the measures to compare with the analog.
