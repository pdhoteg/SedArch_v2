# Bird's-foot lobes: river-dominated delta into calm water

**Setting.** One mud-rich river into a shallow bay, no waves, no tides.

**Nearest analog.** Wax Lake Delta, Louisiana, 1973-2016 (Shaw 2013, PhD thesis, University of Texas at Austin; Shaw et al. 2018, Earth Surface Dynamics 6, 1155-1168, doi:10.5194/esurf-6-1155-2018).

**What to check.** Numbers of the run as given, after 43 years (1973-2016). "Delta" is ground higher than 0.43 m below sea level where the bay was deeper at the start; "land" is ground above sea level where the bay was below it.

- Delta 46.6 km2, land 35.5 km2. The delta grows by 1.62 km2/a, the land by 1.28 km2/a (lines fitted to years 1-29).
- Advance: the farthest tip about 270 m/a, the front averaged over the width of the grid 164 m/a.
- 72 % sand in the delta (measured 67 %, to which the mud was calibrated), 45 % in the whole deposit, with 0.9 m of mostly mud over the rest of the bay.
- Foreset slope 0.23 % over the first 500 m beyond the front (0.19 to 0.27 %), 0.40 % in the steepest 100 m.
- 32 % of the sand and 83 % of the mud leave the grid.
- The river reaches the east edge of the grid in year 30 (2003). From then on its sand leaves there and the delta all but stops growing: compare growth rates before that year, not the final area.
- Much of this is chance. The floor of the bay has a random roughness of 0.1 m. On eight such floors, this run among them, the river built seven deltas; on the eighth it left over the side of the grid at once. The seven grew by 1.49 to 1.71 km2/a, but ended with 40 to 71 km2, 64 to 75 % sand and the river first at an edge in year 19 to 40.

**Measured inputs.** Water 4800 m3/s: this daily discharge is exceeded 6 % of the time, 1986-2012 (Shaw 2013, ch. 4). Supply 25.6 Mt/a, 18 % sand: the lower end of 25.6-38.4 Mt/a (Kim et al. 2009, supplement, as cited by Shaw 2013, ch. 2). Bay flat 2.3 m below mean lower low water, taken as sea level, and sand of 0.18 mm (Shaw 2013, ch. 3). mud_with_sand 0.49: a delta of 67 % sand (Roberts et al. 1997, as cited by Shaw 2013).

**Calibrated, not measured: the mud of 0.004 mm.** It is set so that the delta, not the whole deposit, holds the measured 67 % sand (Roberts et al. 1997, as cited by Shaw 2013, ch. 2). It was set with an earlier rule for the direction of the river, which gave 68 %; the present rule gives 72 %, and the size was left as it was, because chance alone moves the share by as much. The source says 67 % "sandy deposits", which may mean sandy beds; the match assumes grains of sand. The size stands in for the tides and waves that carry mud out of the bay, which this example leaves out. The sand share is therefore no test of the model, and the growth depends on the choice (table).

**Assumed.** One flood discharge for the whole flood time (its share of the time is measured), 2650 kg/m3 and porosity 0.4, the low plain of 1 to 0.3 m over 3 km, the ramp of 1 km, the grains of the older ground, and a constant sea level.

**Against nature.**

- Area: Shaw et al. (2018) give 38.6 km2 in 1974, 113.4 km2 in 2016 and a steady 1.72 km2/a. They join the tips of the channels under water into one outline, with the water between the islands and what had been built under water before 1974; the run starts from an empty bay and counts only ground above -0.43 m. So compare the growth: 1.62 against 1.72 km2/a. The match is partly luck: 32 and 38.4 Mt/a, also measured, give 2.1 and 2.7 km2/a. The land above water was 50 km2 in 2015 (Olliver and Edmonds 2017, as cited by Shaw et al. 2018), here only 35.5 km2, as the river leaves the grid from year 30 on.
- Advance: the sources disagree. Channel tips advance 60-116 m/a (Shaw et al. 2018), but a model fitted to surveys gives 270 m/a and 5.0 km2/a above -0.43 m for 1980-2002 (Parker and Sequeiros 2006, as cited by Shaw 2013). The farthest tip here is as fast as the second, the area grows as in the first.
- Foreset: at most 0.1-0.2 % in the west and 1 % in the east (Shaw 2013); the run is a little steeper than the west.
- Form: the river has one channel at a time and moves its mouth, so it lays lobe beside lobe. The Wax Lake Delta has several channels at once, with islands between them. The bed of the river here meets the sea at sea level.
- The strip raised along the river on the low plain, up to 2.6 m above it when the river is longest, is its bed: a river that grows longer over a flat bay must stand higher at the source to keep its slope of 0.014 %. That it stands above the plain as a bare ridge one cell wide is a limit of the model, which builds no levees.

| Run | Delta (km2) | Growth before the edge (km2/a) | Land (km2) | Sand in the delta (%) | Sand in the whole deposit (%) | Sand, mud that leave (%) | River at an edge in year |
|---|---|---|---|---|---|---|---|
| **As given: 25.6 Mt/a, mud 0.004 mm** | 46.6 | 1.62 | 35.5 | 72 | 45 | 32, 83 | 30 |
| 32 Mt/a | 68.4 | 2.13 | 54.9 | 65 | 47 | 28, 84 | 32 |
| 38.4 Mt/a | 76.5 | 2.72 | 61.4 | 63 | 47 | 35, 85 | 28 |
| Steps of 1/3 year | 66.6 | 1.72 | 50.8 | 65 | 46 | 11, 79 | 39 |
| Mud 0.0025 mm | 59.5 | 1.40 | 46.5 | 82 | 66 | 0.5, 90 | never |
| Mud 0.005 mm | 76.2 | 2.15 | 57.7 | 53 | 38 | 19, 73 | 35 |
| Mud 0.02 mm | 105.8 | 5.5 | 55.3 | 19 | 17 | 60, 61 | 14 |

The final areas depend on the year in which the river finds an edge, the growth before that does not: compare the growth.

Run (from `SedArch_Python_GUI_v2`):

```bash
python -m sedarch examples/04_birdsfoot_lobes/run.toml
```

The result is written to `examples/04_birdsfoot_lobes/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 04_birdsfoot_lobes` prints the measures to compare with the analog.
