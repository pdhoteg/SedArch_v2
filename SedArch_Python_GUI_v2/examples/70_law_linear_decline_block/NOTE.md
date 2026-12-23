# Erosion law: linear decline of incision with the load

**Setting.** A block 40 x 30 km, nearly flat at first, rises at 1 m/ka for 5 Ma; its rim is held at base level and water and load leave over it; E = K (P A)^m S^n (1 - Qs/Qc): the load spends the stream's power (law "linear_decline", the undercapacity model; Whipple and Tucker 2002 eq. 11); creep (1 m2/a) moves the ground down the hillslopes, and the rivers take it up.

**Nearest analog.** the undercapacity model of Beaumont et al. (1992) and Kooi and Beaumont (1994).

**What to check.** The rivers erode 5246 km3 and creep moves 108 km3; 5256 km3 leaves over the rim. check_examples.py prints the relief, the lowering against the uplift over the last 10 steps, the concavity of the channels and their slope against the steady-state slope of the law with the load Qs = U A (the sum of the detachment and the transport slopes, Whipple and Tucker 2002 eq. 14), and draws law.png (the surface and the slope-area plot with that curve). The block is in a steady state (ratio 1.000), at most 135 m high (mean 61 m), higher than both end members (68 and 69) because the slopes add: the load uses up part of the stream's power. The channels have the slope of eq. 14 (median ratios 0.99, 1.00 and 1.01), with a concavity of 0.43.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/70_law_linear_decline_block/run.toml
```

The result is written to `examples/70_law_linear_decline_block/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 70_law_linear_decline_block` prints the measures to compare with the analog.
