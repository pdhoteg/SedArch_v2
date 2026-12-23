# Braided gravel sheet: high-load rivers on a steep plain

**Setting.** Two bedload rivers, strong lateral reworking.

**Nearest analog.** Canterbury Plains (Waimakariri and Rakaia rivers), New Zealand.

**What to check.** Channels entrenched near the apex, spreading downstream into a wide, often-switching sheet of gravel and sand (coalescing braided fans), little mud kept, slope about 0.4 %.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/02_braided_gravel_sheet/run.toml
```

The result is written to `examples/02_braided_gravel_sheet/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 02_braided_gravel_sheet` prints the measures to compare with the analog.
