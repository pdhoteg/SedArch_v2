# Erosion law: tools and cover, parabolic

**Setting.** A block 40 x 30 km, nearly flat at first, rises at 1 m/ka for 5 Ma; its rim is held at base level and water and load leave over it; E = K (P A)^m S^n (1 - 4 (Qs/Qc - 1/2)^2): the load is both the tools and the cover, most incision at half the capacity (law "parabolic", Whipple and Tucker 2002 eq. 13); creep (1 m2/a) moves the ground down the hillslopes, and the rivers take it up.

**Nearest analog.** the tools-and-cover effect of Sklar and Dietrich (1998) in its parabolic form.

**What to check.** The rivers erode 5113 km3 and creep moves 1522 km3, 14 times as much as in example 70; 5174 km3 leaves over the rim. check_examples.py prints the relief, the lowering against the uplift over the last 10 steps, the concavity of the channels and their slope against the steady-state slope of the law with the load Qs = U A (Whipple and Tucker 2002 eq. 16), and draws law.png (the surface and the slope-area plot with that curve). The block lowers nearly as fast as it rises (ratio 0.997) but stands more than twice as high as example 70: at most 363 m (mean 139 m against 61 m). With no load the law does not cut, so the channel heads, which get their load only from creep, rise until the creep slopes deliver it; the hills are high and the valley floors low. Below the heads the channels have the slope of eq. 16 (median ratios 1.12 for 10-39 cells and 1.03 above; 1.46 at 2-9 cells, near the heads), with a concavity of 0.34.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/71_law_parabolic_block/run.toml
```

The result is written to `examples/71_law_parabolic_block/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 71_law_parabolic_block` prints the measures to compare with the analog.
