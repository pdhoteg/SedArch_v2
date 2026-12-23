# Erosion law: saltation-abrasion

**Setting.** A block 40 x 30 km, nearly flat at first, rises at 1 m/ka for 5 Ma; its rim is held at base level and water and load leave over it; E = K Qs/W (1 - Qs/Qc) (P A)^-1/4 S^-1/2: wear by saltating grains whose hops lengthen with the shear stress (law "saltation", Gasparini et al. 2007 eq. 20, from Sklar and Dietrich 2004); creep (1 m2/a) moves the ground down the hillslopes, and the rivers take it up.

**Nearest analog.** the saltation-abrasion model of Sklar and Dietrich (2004) as cast by Gasparini et al. (2007, Fig. 1).

**What to check.** The rivers erode 4135 km3 and creep moves 2649 km3; 4475 km3 leaves over the rim, less than the uplift of 5320 km3: the block is still rising. check_examples.py prints the relief, the lowering against the uplift over the last 10 steps, the concavity of the channels and their slope against the steady-state slope of the law with the load Qs = U A (Gasparini et al. 2007 eq. 20), and draws law.png (the surface and the slope-area plot with that curve). The slope of saltation-abrasion has a peak: steeper channels make longer hops and fewer impacts. Below about 3 km2 of drainage even that peak erodes less than the uplift (0.86 U at 2 km2), so no steady state exists there (Gasparini et al. 2007): 177 of the 304 nodes with 2-9 cells of drainage have none, and the heads rise to 2356 m (mean 795 m), about six times the relief of examples 71-73, held only by creep. Lower down the channels are near the steady slope (median ratios 1.53 for 10-39 cells and 1.34 above), with a concavity of 0.55. The log reports 33 of the 500 sub-steps whose heights did not settle (the law has two slopes for one erosion rate, either side of the peak).

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/74_law_saltation_block/run.toml
```

The result is written to `examples/74_law_saltation_block/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 74_law_saltation_block` prints the measures to compare with the analog.
