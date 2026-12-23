# Strandplain drift: wave-built shoreface fed by longshore drift

**Setting.** Small river in the south, oblique swell from the south-east.

**Nearest analog.** Nayarit strandplain, Pacific coast of Mexico.

**What to check.** Shoreline prograding 1-3 km, most at the river and tapering downdrift to the north (asymmetric strandplain), sandy shoreface over offshore mud.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/07_strandplain_drift/run.toml
```

The result is written to `examples/07_strandplain_drift/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 07_strandplain_drift` prints the measures to compare with the analog.
