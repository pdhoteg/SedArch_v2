# Sand sea and damp sand sheets: water table control

**Setting.** A west wind of 15 m/s at 10 m blowing 7 % of the time (drift potential 1021 vector units; Kok et al. 2012, Fig. 3.4) blows the loose sand of a sand sea for 1 ka in steps of 50 a as slabs (Werner 1995: slab height 1/3 of the 3 m cell, hops of 5 cells, 0.6 on sand and 0.4 on bare ground, shadow 15 degrees, repose 30 degrees, periodic edges) at the saturated flux of Duran et al. (2011). The ground is lifted down to the water table: the sand sea stands 10 m above it, the damp flat downwind lies at it, and the sand that crosses the flat climbs back onto the sand sea over the joined edges. Each step is classed by its environment: wind deposits no thicker than their height above the water table are sand sheets (high water table, Kocurek and Nielson 1986), the rest dunes.

**Nearest analog.** Sand seas and their damp margins: dunes where sand is available, sand sheets where a high water table limits the sand the wind can take (Kocurek and Nielson 1986; Kocurek and Lancaster 1999).

**What to check.** The water table control: 7 % of the wind-laid node-steps of the dry sand sea are sand sheet against 16 % on the damp flat at the water table (Kocurek and Nielson 1986); the sand sea keeps 29 m of relief, and the dunes that cross the flat stand 1.7 m above it on average. No sand leaves the grid (periodic edges).

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/85_sand_sea_damp_sheets/run.toml
```

The result is written to `examples/85_sand_sea_damp_sheets/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 85_sand_sea_damp_sheets` prints the measures to compare with the analog.
