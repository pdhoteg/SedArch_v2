# Carried facies down the steepest slope

**Setting.** The run of example 96 (the three factories of Burgess 2013, Table 2, on 50 x 50 cells of 100 m with a wrapped grid, relative sea level rising 0.05 m/ka, 1000 ka in steps of 1 ka) with the steepest-slope transport of CarboCATLite (downslope_transport = true): 0.75 of what the euphotic and 0.25 of what the oligophotic factory make (Burgess 2013, Table 2) starts a flow where the drop to the lowest neighbour is over 0.3 and 0.2 m; the flow goes to the lowest neighbour while the slope is over 0.3 and 0.2 m/m or, at each try, with a chance of 0.7, and else lays half where it is, all when under 1 cm (CarboCATLite's parameter file); it is laid as sediments 4 and 5 and counted as facies of their own in the statistics.

**Nearest analog.** Model Run 3 of CarboCAT (Burgess 2013, Computers & Geosciences 53, 129-140, Sect. 2.8.3, Fig. 8 and Table 2): the transported facies make up 10 % of the planform area and are thinner than those made in place; the progradation/aggradation ratio rises to 0.57 from 0.20 without transport.

**What to check.** The flows carry 0.131 km3 (euphotic 0.070, oligophotic 0.060). Carried facies are 0.073 of the map over the steps and 0.084 in the last step, against the 10 % of the planform area of Burgess (2013, Model Run 3); the progradation/aggradation ratio rises from 0.20 without transport (example 96) to 0.40, against his 0.57; completeness 0.59. The factories hold about 380 to 470 nodes each in the second half, the units at the centre cannot be told from an exponential (p 0.54) and their order from a random one. No number is tuned: the shares are his, the gradients and the chance to carry on are CarboCATLite's

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/100_downslope_carried_facies/run.toml
```

The result is written to `examples/100_downslope_carried_facies/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 100_downslope_carried_facies` prints the measures to compare with the analog.
