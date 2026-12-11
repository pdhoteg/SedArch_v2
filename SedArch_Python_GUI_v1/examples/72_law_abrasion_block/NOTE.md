# Erosion law: abrasion by the bed load

**Setting.** A block 40 x 30 km, nearly flat at first, rises at 1 m/ka for 5 Ma; its rim is held at base level and water and load leave over it; E = K Qs/W (1 - Qs/Qc): wear by the bed load in a channel W = (P A)^1/2 wide, the linear cover of Sklar and Dietrich (law "abrasion", the generalized abrasion model of Gasparini et al. 2007 eq. 27, after Parker 2004); creep (1 m2/a) moves the ground down the hillslopes, and the rivers take it up.

**Nearest analog.** abrasion of bedrock channels by saltating bed load (Sklar and Dietrich 2004; Gasparini et al. 2007 Fig. 3-4).

**What to check.** The rivers erode 5112 km3 and creep moves 1468 km3; 5179 km3 leaves over the rim. check_examples.py prints the relief, the lowering against the uplift over the last 10 steps, the concavity of the channels and their slope against the steady-state slope of the law with the load Qs = U A (Gasparini et al. 2007 eq. 30), and draws law.png (the surface and the slope-area plot with that curve). As in example 71 the law needs tools: the heads rise until creep feeds them (at most 423 m, mean 134 m) and the block lowers as fast as it rises (ratio 1.001). The channels have the slope of eq. 30 (median ratios 1.09 for 10-39 cells and 1.10 above, 1.52 at 2-9 cells), only a little above the transport slope, as the wear by the load is strong for K = 5e-3 1/m; the concavity is 0.39.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/72_law_abrasion_block/run.toml
```

The result is written to `examples/72_law_abrasion_block/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 72_law_abrasion_block` prints the measures to compare with the analog.
