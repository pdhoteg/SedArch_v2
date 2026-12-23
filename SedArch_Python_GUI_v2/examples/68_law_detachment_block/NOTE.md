# Erosion law: detachment-limited stream power

**Setting.** A block 40 x 30 km, nearly flat at first, rises at 1 m/ka for 5 Ma; its rim is held at base level and water and load leave over it; E = K (P A)^m S^n, the load plays no part (law "detachment", the default; K = 1e-4, m = 1/2, n = 1); creep (1 m2/a) moves the ground down the hillslopes, and the rivers take it up.

**Nearest analog.** detachment-limited bedrock rivers (Howard and Kerby 1983; Whipple and Tucker 1999).

**What to check.** The log ends with the landform-dynamics totals: the rivers erode 5283 km3, creep moves 56 km3 and 5288 km3 leaves over the rim, the uplift of the block. check_examples.py prints the relief, the lowering against the uplift over the last 10 steps, the concavity of the channels and their slope against the steady-state slope of the law with the load Qs = U A (S = U/K (P A)^-1/2, the slope at which the law erodes as fast as the block rises), and draws law.png (the surface and the slope-area plot with that curve). The block reaches a steady state: it lowers as fast as it rises (ratio 1.000), stands at most 60 m high (mean 31 m) and the channels have the slope of the law (median ratio 1.01 for 2-9 cells of drainage, 1.03 for 10-39 cells and 1.04 above) with a concavity of 0.41 (the law: 0.5; creep rounds the heads). The load plays no part, so this is the reference for examples 69-74.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/68_law_detachment_block/run.toml
```

The result is written to `examples/68_law_detachment_block/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 68_law_detachment_block` prints the measures to compare with the analog.
