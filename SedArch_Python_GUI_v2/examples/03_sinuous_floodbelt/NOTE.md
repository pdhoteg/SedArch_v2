# Sinuous floodbelt: the Mississippi near Ferriday, last 5,000 years

**Setting.** One great mud-rich river with bends on a plain that sinks 1.5 m/ka, between uplands; 5,000 years in steps of 50 (280 x 180 cells of 500 m; judged in the last 60 km of the valley).

**Nearest analog.** Mississippi floodplain near Ferriday, Louisiana (Aslan and Autin 1999, Journal of Sedimentary Research 69, 800-815, belts and plain; Saucier 1994, Geomorphology and Quaternary Geologic History of the Lower Mississippi Valley, levees; Kesel et al. 1992, Earth Surface Processes and Landforms 17, 711-733, load and bends; Hudson and Kesel 2000, Geology 28, 531-534, bends; Wu et al. 2025, doi:10.1126/sciadv.adv7637, banks).

**What to check.** **Main result.** Ten random grounds, this run among them; mean and range. Water, load and banks are those of the real river and nothing is set from the belts; **its sand spreads too widely**.

Fits nature:

- Mud where no belt came: 6.4 m thick (5.2 to 7.9); nature 5 to 10 m. This is no test: the sinking is set to it.
- The speed of the bends along the river, 19 m/yr, is near the 24 m/yr of Kesel et al. (1992), somewhat slower; in the fastest place of each bend it is too low (below).

Does not fit:

- **Over 1 m of sand lies under 95 % of the valley (93 to 99).** On the map of Aslan and Autin (1999, fig. 2) belts take up about 55 % (46 to 67, our reading). The map does not show buried belts, so the two are not quite the same thing.
- **Belts are 29 km wide (17 to 50)**, side by side without mud between them; nature 5 to 10 km (simple) and 10 to 15 km (complex).
- **The river comes to one place 4.4 times (3.8 to 5.2)**; nature 3 belts in 5,000 years. It changes course 7 times in the whole valley of 140 km.
- **Belts 13 m thick (12 to 14)**; nature 20 to 30 m. That is the depth of the pools in the bends; the model has one mean depth.
- The river stands 1.1 m above the plain over 5 km away; the crests of the levees 4.6 m (Saucier 1994).

**The result depends on the distance from the inlet.** The river enters straight at one point: its first 20 widths (39 km) are held straight, and the speed of its bends grows to its full value over the next 20, to 77 km. So sand and belts widen down the valley. Mean and range of the ten grounds:

| Distance from the inlet (km) | Over 1 m of sand (% of the valley) | Width of a belt (km) |
|---|---|---|
| 10 to 40 | 24 (9 to 34) | 3.0 (2.5 to 3.5) |
| 40 to 80 | 68 (47 to 85) | 8.5 (4.5 to 19) |
| **80 to 138, the part that is judged** | 95 (93 to 99) | 29 (17 to 50) |

The last 60 km are judged because the straight inlet touches them least. This was set before the first run. In windows of 20 km from 80 km on, the sand covers 94, 96 and 96 %: it no longer clearly rises (last less first 2.4 +- 1.9 points, standard error). The belts are 27, 29 and 37 km wide there (each +- 4), so they may still be growing. A window nearer the inlet comes close to the map, 52 % at 40 to 60 km, but for the wrong reason: the bends have not grown yet. **That is not a match.**

**What a map would show.** A belt under mud may still show on a map by its levees, but under how much mud is not known. So both counts are given, in % of the valley: over 1 m of sand anywhere 95; last belt under less than 0.5 m of mud 38 (25 to 59), under less than 1 m 56 (43 to 73), under less than 2 m 77 (71 to 86). The second is close to 55, but the limit decides it: this is not a match.

**Why the sand spreads.** By the bends, not by changes of course: 84 % of the valley is first reached by the river moving slowly sideways and 3 % by a jump of over 5 km; the rest it held from the start or never reached. A belt is 10 km wide after 600 years, 17.5 after 1,000 and 23.5 after 1,800; the complex belts of nature, 10 to 15 km, are about 1,800 years old. Without bends the sand lies under 14 %, in belts 2.8 km wide, and the river hardly ever changes course. When the river jumps it does not seek its old belts, which stand higher: 46 % of the cells it comes to are old belt, 64 % of the ground there is.

**The speed of the bends.** `bank_migration` 0.06 was set once, from the 59 m/yr of Hudson and Kesel (2000), the mean over the bends near Natchez of the fastest place in each. That was before mud slowed the banks in the model. With `mud_bank_speed`, measured on this river (Wu et al. 2025), this run gives 32 m/yr in Hudson's measure and 19 along the whole river, where Kesel et al. (1992) have 24. So the bends move at about half of Hudson's speed and somewhat under Kesel's, **and even so the sand is too wide**. The measured speeds already hold the mud of the banks, so the two inputs count it twice. With 0.115, which gives 57 m/yr in Hudson's measure and 33 along the river, the sand lies under 99.5 % of the valley.

**This run** is ground 3, the first of the ten. It was fixed as the stored one before the settings and the program were final, and kept without regard to its result: sand under 93 % of the valley, belts 22 km wide, 7 changes of course, 4.2 comings to one place, 30 and 18 m/yr.

**Measured inputs.** Water 30,000 m3/s, the effective discharge at Vicksburg (Biedenharn and Thorne 1994, as given in a guide of the US Army Corps of Engineers). Load 363 million m3/yr, 33 of them bed load, taken as the sand (Kesel et al. 1992, table II; the bed load is their assumption). Mud banks at 0.31 of the speed of the river's own belt (0.26 to 0.37, from Wu et al. 2025, fig. 7A, with clay as 73 % of the mud). A change of course at 0.8 channel depths above the plain (Mohrig et al. 2000). Flood mud thins over 2,550 m (Tornqvist and Bridge 2002, at Bayou Lafourche) to 0.2 of the rise of the bed far away (Karssenberg and Bridge 2008). Valley 50 km wide (Aslan and Autin 1999).

**Derived.** `flood_share` 0.47, from a mean flow of 16,105 m3/s (Kesel et al. 1992) and 13 % of the days above 30,000 (0.46 to 0.53). Slope of the ground 8.1e-5, that of the river for its load times 1.35 for the length of its bends; the valley has 5e-5 to 7e-5.

**Assumed.** Sinking of 1.5 m/ka, for the 5 to 10 m of mud of the last 5,000 years: **the thickness of the plain is an input.** Grains of 0.3 and 0.02 mm; the volumes of the load hold pores; the older ground is 80 % mud, mixed evenly; one flood discharge for all of the flood time; uplands 20 m high and 80 % mud (the bluffs at Natchez are higher; 43 m above the plain changes little, see the table); a plain that begins 2.5 to 3.5 river widths from the river, which rests on the levees of this river and is ASSUMED for others (half or twice the distance: 6 to 9 changes of course, the sand the same within about its scatter).

**What the model lacks.** The pools of the bends, so belts are too thin; high levees; point bars muddier upward; mud that fills the courses the river has left (only loops cut off can fill, with `mud_plugs`); a river divided between two courses, which Aslan and Autin (1999) give as the likelier cause of the narrow belts. In nature the river of the southern valley changed its course four times in 5,000 years, mostly into courses it had left before (Aslan et al. 2005, Journal of Sedimentary Research 75, 650-664); this one changes more often, and has no rule that leads it back into them. 30,000 m3/s is above the rivers measured for the law of the river's shape (up to 21,600).

**The side of the grid.** The river cuts into the uplands. With uplands 20 km wide it stays 7 km or more from the side on all ten grounds, with 30 km 15 km, and the numbers are the same within their scatter. With 5 km it reaches the side on all ten. There the side cuts off a bend and the river takes a new course, which is not real.

**Other inputs,** one change each, means of ten grounds. Changes: changes of course in the valley of 140 km; the rest in the last 60 km of it. Speeds: mean of the fastest place of each bend (Hudson) and mean along the river (Kesel). For chance: the standard error of the base is 0.2 changes, 0.6 % of sand and 3 km of width.

| Run | Changes of course | Comings to one place | Over 1 m of sand (% of the valley) | Belt under less than 0.5, 1, 2 m of mud (%) | Width of a belt (km) | Speed, Hudson (m/yr) | Speed, Kesel (m/yr) |
|---|---|---|---|---|---|---|---|
| **As given** | 7.1 | 4.4 | 95 | 38, 56, 77 | 29 | 32 | 19 |
| No bends | 0.3 | 1.4 | 14 | 11, 11, 13 | 3 | - | - |
| Bends set to 59 m/yr in this run (`bank_migration` 0.115) | 10.0 | 5.9 | 99.5 | 63, 79, 92 | 50 | 57 | 33 |
| Sand supply half | 1.8 | 2.3 | 89 | 51, 68, 83 | 41 | 34 | 19 |
| Sand supply three times | 18.0 | 8.9 | 92 | 36, 48, 63 | 15 | 34 | 22 |
| Sinking 1.0 m/ka | 5.6 | 3.5 | 92 | 54, 71, 86 | 31 | 33 | 18 |
| Sinking 2.0 m/ka | 9.4 | 5.8 | 94 | 32, 48, 67 | 24 | 32 | 19 |
| `avulsion_depths` 0.4 | 24.1 | 11.8 | 97 | 35, 52, 74 | 27 | 36 | 24 |
| `avulsion_depths` 1.2 | 1.6 | 2.0 | 91 | 53, 67, 82 | 39 | 31 | 17 |
| Plain looked for at half the distance | 5.9 | 3.9 | 95 | 40, 57, 79 | 34 | 31 | 18 |
| Plain looked for at twice the distance | 9.2 | 4.9 | 93 | 43, 57, 74 | 27 | 33 | 20 |
| `mud_bank_speed` 0.20 | 5.9 | 4.1 | 89 | 36, 52, 69 | 18 | 28 | 16 |
| `mud_bank_speed` 0.26 | 7.7 | 4.5 | 91 | 36, 53, 72 | 23 | 31 | 19 |
| `mud_bank_speed` 0.37 | 8.6 | 4.7 | 98 | 39, 59, 80 | 40 | 35 | 21 |
| `mud_bank_speed` 1: mud slows nothing | 10.6 | 4.9 | 100 | 52, 70, 91 | 50 | 42 | 26 |
| `mud_plugs` on | 7.9 | 4.8 | 95 | 40, 57, 76 | 31 | 32 | 19 |
| Steps of 25 years | 7.1 | 4.1 | 91 | 39, 55, 74 | 30 | 33 | 19 |
| Cells of 250 m | 8.2 | 4.7 | 93 | 41, 59, 78 | 28 | 30 | 18 |
| Cells of 1,000 m: too coarse, half a river width | 7.8 | 4.8 | 96 | 43, 59, 79 | 39 | 35 | 22 |
| Uplands 30 km wide | 7.4 | 4.9 | 94 | 40, 58, 76 | 29 | 33 | 20 |
| Uplands 5 km wide: the river reaches the side of the grid | 4.3 | 5.6 | 91 | 29, 45, 68 | 30 | 36 | 22 |
| Uplands 43 m high, not 20 | 9.5 | 4.4 | 94 | 38, 55, 77 | 31 | 30 | 19 |
| 20,000 years (one ground) | 34.0 | 18.1 | 100 | 29, 46, 56 | 50 | 31 | 20 |

`output/belts.png` shows the sand, when the river was last at each place, and a section.

Run (from `SedArch_Python_GUI_v2`):

```bash
python -m sedarch examples/03_sinuous_floodbelt/run.toml
```

The result is written to `examples/03_sinuous_floodbelt/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 03_sinuous_floodbelt` prints the measures to compare with the analog.
