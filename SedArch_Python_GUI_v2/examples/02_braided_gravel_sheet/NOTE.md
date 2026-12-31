# Braided gravel sheet: a high-load river on a steep plain

**Setting.** One gravel river, strong lateral reworking.

**Nearest analog.** The Waimakariri River on the Canterbury Plains, New Zealand (Hudson 2005, Environment Canterbury Report R05/15; Hicks et al. 2002, IAHS Publ. 276, 373-380).

**What to check.** Numbers of the run as given, at 5 ka; the four reaches are 0.2-4, 4-8, 8-12 and 12-15.8 km from the west edge, slopes and thicknesses means within 1 km of the middle.

- Slope 0.44, 0.46, 0.46 and 0.43 % (0.39 to 0.41 % at the start; the measured bed 0.48 %).
- Thickness 6.8, 4.5, 2.3 and 0.4 m, at most 10.0 m; the surface rises more than 1 m on 65.6 of the 160 km2.
- Shares of 28, 0.5 and 0.02 mm in the deposit: 90, 5 and 5 % in the first 4 km, 89, 6 and 5 % at 4-8 km, 88, 7 and 5 % at 8-12 km, 82, 13 and 5 % beyond: a gravel sheet with little mud that hardly fines.
- The river changes its course 364 times.
- As much as 98 % of the supply leaves the grid, nearly all of it mud: 99.9 % of the mud, 99 % of the sand, 76 % of the gravel, 83 % of the bedload.

**Measured inputs.** Mean annual flood 1520 m3/s, bedload 260000 +- 10000 m3/a (Griffiths 1991) and suspended load 3.1 Mt/a (Hicks 1998), all as given by Hudson (2005, p. 1). Size 28 mm: d50 of the bed at Crossbank, where the bed slopes 0.48 % and is 1 km wide (Hicks et al. 2002, citing Carson and Griffiths 1989, J. Hydrol. 109, 201-220).

**Assumed.** The flood lasts one day a year (flood_share 0.00274). The bedload volume includes the pores and is 70 % gravel and 30 % sand. The suspended load has 2650 kg/m3 and porosity 0.4 and is all of 0.02 mm. The sizes 0.5 and 0.02 mm, the grains of the older ground, mud_with_sand 0.05 (the default 1, made for sand rivers with floodplains, would make half of the sheet mud), and the same rates for 5 ka.

**Against nature.**

- The river law has one channel, 160 m wide and 2.4 m deep in flood, not braids over a bed 1 km wide. For the load of the flood that matters less than it seems: by the same law one channel needs a slope of 0.40 %, twelve channels that share water and load 0.49 %.
- The assumed flood time decides the outcome (table). With 1.5 days a year the river carries its whole load, cuts one channel and builds no sheet; with 12 hours the sheet is three times as thick at the source.
- Gravel leaves over the east edge, and at times over the south and north edges; in nature it stops short of the coast.
- The load in flood is some 470 times what the law gives for a river that shapes its own bed (the log says so), and its mean grain, 19.8 mm, is finer than in the rivers measured for the law (27 to 167.5 mm).
- The low strip in the first 100 m, behind the source, is not a landform: a river that comes in over a grid edge is not let back to that edge, so the sheet does not fill it.

| Flood time, supply | Slope by reach (%) | Mean thickness 0.2-4 km (m) | Thickest (m) | Area above 1 m (km2) | Changes of course | Bedload that leaves (%) |
|---|---|---|---|---|---|---|
| 0.5 day a year | 0.64, 0.62, 0.50, 0.44 | 19.6 | 27.0 | 102 | 1498 | 46 |
| **1 day a year (this run)** | 0.44, 0.46, 0.46, 0.43 | 6.8 | 10.0 | 65.6 | 364 | 83 |
| 1.5 days a year | 0.40, 0.39, 0.42, 0.38 | none, cut by up to 4.3 m | 0.8 | 0 | 0 | 100 |
| 1 day a year, supply x 1.5 | 0.55, 0.55, 0.50, 0.44 | 14.8 | 20.1 | 101 | 1069 | 71 |

Run (from `SedArch_Python_GUI_v2`):

```bash
python -m sedarch examples/02_braided_gravel_sheet/run.toml
```

The result is written to `examples/02_braided_gravel_sheet/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 02_braided_gravel_sheet` prints the measures to compare with the analog.
