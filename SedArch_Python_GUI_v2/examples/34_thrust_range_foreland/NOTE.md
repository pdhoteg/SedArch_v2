# Thrust range and foreland: a rising range cut by rivers

**Setting.** A thrust ramp (dip 30, 1 m/ka of slip) under a coastal plain lifts a block 4 km wide and 7 km long, plunging at its ends, at 0.5 m/ka into a range over 500 ka; rain (1 m/a of runoff) drains down the land along the steepest paths, through hollows and lakes, to the sea and cuts the range by stream power (detachment-limited incision); the debris builds fans at the foot of the range, fills the trough behind it and pushes the coast out.

**Nearest analog.** young ranges at thrust fronts with transverse rivers, such as the Siwalik front of the Himalaya and the foothills of western Taiwan.

**What to check.** The log gives 0.5 m of uplift per m of slip (sin 30) over the range (x = 2.5-6.5 km, y = 1.5-8.5 km, less toward its ends): 250 m in 500 ka at the centre. Stream power lowers it by about 1.7 km3 (a third of the 5.6 km3 of uplift): the crest only by about 20 m, the steep front and back by 80 to 100 m, cut into valleys about 20-30 m deep that reach back into the range (south-north profile at x = 6 km). The debris builds gravelly fans up to about 90 m thick at the foot of the front (x = 6.6-7.5 km) and up to about 85 m thick in the trough behind the range (x = 1-2.4 km), sand over the coastal plain, and moves the coast about 1.7 km out (mean shoreline x = 8.8 to 10.5 km), with mud spread offshore. About 0.43 km3 reaches the sea and 0.17 km3 is carried off the grid, mostly mud in the plume.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/34_thrust_range_foreland/run.toml
```

The result is written to `examples/34_thrust_range_foreland/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 34_thrust_range_foreland` prints the measures to compare with the analog.
