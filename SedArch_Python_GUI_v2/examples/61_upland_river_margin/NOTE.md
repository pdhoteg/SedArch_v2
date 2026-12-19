# Upland river margin: landform dynamics from source to shelf

**Setting.** An uplifting upland drains across a coastal plain to a shelf and slope; [landformDynamics] builds the drainage from the surface in every sub-step, cuts the valleys by stream power, lays part of the load on the plain and spreads the rest down the sea floor, while creep smooths land and sea floor; sea level falls 5 m and rises again.

**Nearest analog.** small mountainous rivers feeding narrow shelves (Milliman and Syvitski 1992), modelled as in the source-to-sink landscape-evolution studies of Salles et al. (2018) and Ding et al. (2019).

**What to check.** The log ends with the landform-dynamics totals: the rivers erode 0.48 km3 and bring 0.42 km3 to the sea, creep moves 0.023 km3 and 0.15 km3 leaves over the open edges; the surface budget of landform dynamics is -0.149 km3, the same as the loss. The upland rises 30 m at its crest (uplift 0.3 m/ka) and stands at 108 m at the end; the rivers cut valleys up to 22 m deep into it (LD_EROSION summed over the steps). Of the 0.33 km3 laid down, 0.17 km3 fills the coastal plain (x 6-10 km) up to sea level, 0.15 km3 builds the shelf (x 10-13 km) and 0.02 km3 reaches the slope; the mean shoreline advances 2.8 km (6.1 to 8.9 km). The deposit has the basement mix (gravel 10 %, sand 50 %, mud 40 %): this phase of landform dynamics does not sort grains. check_examples.py shows that budget.csv and the final layers of the result agree within 0.1 %. LD_DISCHARGE maps the drainage (up to 0.56 m3/s at the coast).

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/61_upland_river_margin/run.toml
```

The result is written to `examples/61_upland_river_margin/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 61_upland_river_margin` prints the measures to compare with the analog.
