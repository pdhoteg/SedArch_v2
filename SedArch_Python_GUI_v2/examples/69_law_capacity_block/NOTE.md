# Erosion law: transport-limited rivers

**Setting.** A block 40 x 30 km, nearly flat at first, rises at 1 m/ka for 5 Ma; its rim is held at base level and water and load leave over it; the rivers carry their capacity Qc = Kc (P A)^1.5 S and erode or lay down toward it (law "capacity", Whipple and Tucker 2002 eq. 4-5); creep (1 m2/a) moves the ground down the hillslopes, and the rivers take it up.

**Nearest analog.** transport-limited, alluvial and gravel-bed mountain rivers (Willgoose et al. 1991; Whipple and Tucker 2002).

**What to check.** The rivers erode 5255 km3 and creep moves 110 km3; 5265 km3 leaves over the rim. check_examples.py prints the relief, the lowering against the uplift over the last 10 steps, the concavity of the channels and their slope against the steady-state slope of the law with the load Qs = U A (the transport slope S = U A/(Kc (P A)^1.5), Whipple and Tucker 2002), and draws law.png (the surface and the slope-area plot with that curve). The block is in a steady state (ratio 1.000), at most 107 m high (mean 52 m): the channels carry exactly the load of the uplift at their capacity (median slope ratio 1.00, 1.01 and 1.01 over the three ranges of drainage area). The concavity, 0.43, is that of the transport slope, which falls as A^-1/2 like the detachment slope of example 68, so the two laws cannot be told apart from steady-state slopes alone (Whipple and Tucker 2002), only from the height: the transport-limited block stands higher (mean 52 m against 31 m).

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/69_law_capacity_block/run.toml
```

The result is written to `examples/69_law_capacity_block/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 69_law_capacity_block` prints the measures to compare with the analog.
