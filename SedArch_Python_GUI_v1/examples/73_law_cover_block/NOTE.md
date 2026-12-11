# Erosion law: exponential bed cover

**Setting.** A block 40 x 30 km, nearly flat at first, rises at 1 m/ka for 5 Ma; its rim is held at base level and water and load leave over it; E = K Qs/W exp(-Qs/Qc): the bare share of the bed falls exponentially with the load (law "cover", Turowski et al. 2007 eq. 14), the same K as example 72; creep (1 m2/a) moves the ground down the hillslopes, and the rivers take it up.

**Nearest analog.** the cover effect of Turowski et al. (2007), fitted to the erosion-mill data of Sklar and Dietrich (2001).

**What to check.** The rivers erode 5112 km3 and creep moves 1473 km3; 5176 km3 leaves over the rim. check_examples.py prints the relief, the lowering against the uplift over the last 10 steps, the concavity of the channels and their slope against the steady-state slope of the law with the load Qs = U A (K Qs/W exp(-Qs/Qc) = U, Turowski et al. 2007; not below the transport slope, where the bed is all covered), and draws law.png (the surface and the slope-area plot with that curve). With the K of example 72 the exponential cover allows a lower slope than the linear one, but with this K the root lies below the transport slope, so the channels sit just above it (median ratios 1.09 for 10-39 cells, 1.15 above, 1.88 at 2-9 cells). Relief and creep are as in example 72 (at most 406 m, mean 136 m; ratio 0.997): at the scale of these cells the two cover forms differ little.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/73_law_cover_block/run.toml
```

The result is written to `examples/73_law_cover_block/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 73_law_cover_block` prints the measures to compare with the analog.
