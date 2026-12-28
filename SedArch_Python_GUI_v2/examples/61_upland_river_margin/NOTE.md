# Upland river margin: landform dynamics from source to shelf

**Setting.** An uplifting upland drains across a coastal plain to a shelf and slope; [landformDynamics] builds the drainage from the surface in every sub-step, cuts the valleys by stream power, lays part of the load on the plain and spreads the rest down the sea floor, while creep smooths land and sea floor; sea level falls 5 m and rises again.

**Nearest analog.** small rivers feeding a narrow shelf from low hills (the lowland class, 100-500 m, of Milliman and Syvitski 1992), modelled as in the source-to-sink landscape-evolution studies of Salles et al. (2018) and Ding et al. (2019).

**What to check.** The log ends with the landform-dynamics totals: the rivers erode 0.48 km3 and bring 0.40 km3 to the sea, creep moves 0.021 km3 and 0.16 km3 leaves over the open edges; the surface budget of landform dynamics is -0.161 km3, the same as the loss. The upland rises 30 m at its crest (uplift 0.3 m/ka) and stands at 108 m at the end; the rivers wear it down by 7.7 m on average (0.08 mm/a) and by up to 22 m in the valleys. Of the 0.31 km3 laid down, 0.16 km3 fills the coastal plain (x 6-10 km) up to sea level, 0.14 km3 builds the shelf (x 10-13 km) and 0.005 km3 reaches the slope; the mean shoreline advances 3.7 km (6.1 to 9.8 km). The deposit has the basement mix (gravel 10 %, sand 50 %, mud 40 %): this phase of landform dynamics does not sort grains. check_examples.py shows that budget.csv and the final layers of the result agree within 0.1 %. LD_DISCHARGE maps the drainage (up to 0.7 m3/s at the coast). Sub-steps: with 2 to 32 in each step the erosion stays within 0.5 %, but the place of the river mouths, and with it the deposit, changes: 0.33 km3 with 2 sub-steps, 0.31 km3 with 16 and with 32. The place of single lobes is not a result to rely on. Unlike nature: the plain fills to a flat at sea level and keeps no seaward slope, and with the open edges a third of the eroded rock leaves the grid.

Run (from `SedArch_Python_GUI_v2`):

```bash
python -m sedarch examples/61_upland_river_margin/run.toml
```

The result is written to `examples/61_upland_river_margin/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 61_upland_river_margin` prints the measures to compare with the analog.
