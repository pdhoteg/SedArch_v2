# Carbonate ramp with an active layer

**Setting.** The three factories of Hidding et al. (2026: 0.5, 0.4 and 0.1 m/ka, k 0.8, 0.1 and 0.005 1/m, saturation 60 W/m2, insolation 400) on a ramp falling 1 m in 300 m (100 x 50 cells of 150 m); the sea level swings 4 m over 200 ka on subsidence of 0.05 m/ka, 1000 steps of 1 ka; what the factories make and 0.05 m/ka of the deposit broken down under water go into the active layer, move down the slope (50, 25 and 12.5 m/yr per unit slope) and settle with a half-life of 0.1 ka; the grid is mirrored in x and periodic in y (a strip of coast).

**Nearest analog.** the baseline run of CarboKitten (Hidding et al. 2026, Geosci. Model Dev. 19, 6207-6229, Fig. 5 and Sect. 5.4.1; the ALCAP example input of the CarboKitten code): a platform builds out over the ramp with a sloping, aphotic-dominated flank.

**What to check.** The log lists the factories with their active-layer settings and the edges (mirror in x, wrap in y) and ends with the volume of each (euphotic 1.034, oligophotic 2.458, aphotic 1.514 km3) and the active-layer totals: 4.405 km3 taken back from the deposit, 9.408 km3 settled, 0.002 km3 loose at the end, at most 58 transport sub-steps in a step. check_examples.py checks the mass of the active layer (made 5.006 + taken back 4.405 = settled 9.408 + loose 0.002 km3, difference 4e-6), compares the loose layer with (r + P) t / ln 2 (both 14.6 mm on the wet nodes in the second half, twice the 7.2 mm of the breakdown alone), so that the floor diffuses with D = d C of 730, 365 and 182 m2/ka for the three factories, and draws ramp.png (the section along the middle row with the dominant sediment of the layers, and what is made against the net deposit by water depth). A flat-topped platform grows at the landward end and keeps up with the sea (1.4 m of water on its top at the end), with a margin at x = 8.0 km and a flank dipping 2.5 degrees (the ramp: 0.19); the top is a mosaic of euphotic and oligophotic sediment, the flank and the toe that builds out over the ramp are oligophotic and aphotic. The active layer moves sediment from the shallows to the flank: the water 0-10 m deep makes 2.910 km3 and keeps 2.797 km3, the deeper zones receive more than they make (10-30 m 0.929 -> 0.981, 30-60 m 0.927 -> 0.978, > 60 m 0.207 -> 0.214 km3). Differences from the CarboKitten run: 1 ka steps instead of 0.2 ka (output size; the automaton moves 1000 times instead of 5000), production and settling integrated within the step instead of added once, and the deposit itself read for breakdown instead of a sediment buffer; the edges are theirs (mirrored in x, periodic in y); no number was tuned.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/94_active_layer_ramp/run.toml
```

The result is written to `examples/94_active_layer_ramp/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 94_active_layer_ramp` prints the measures to compare with the analog.
