# Karst cycle platform: exposure surfaces on a carbonate platform

**Setting.** Carbonate growth on a flat-topped platform under glacial sea-level cycles (20 m swings every 40 ka, rising 10 m in 200 ka); each lowstand exposes the platform top, where rain dissolves the carbonate at 0.1 m/ka (0.5 m of insoluble cover would seal it, but the grown carbonate is pure and leaves no residue).

**Nearest analog.** Pleistocene of the Bahamas and Florida Keys (stacked highstand units separated by karstified exposure surfaces and terra rossa).

**What to check.** Five exposure periods of 28-32 ka (EXPOSURE_MAP), one per lowstand, from 14-46 ka to 172-200 ka; the outer margin is exposed for a shorter time and the slope (x > 11.4 km) stays under water. Each period dissolves about 3 m of the platform top (KARST_MAP), 15 m in all, 1.6 km3 against 4.4 km3 grown (budget row "karst"). Most of it is grown again in the next highstand, so the platform ends only about 3 m thinner (20 m of carbonate against 23 m without [karst]); in the section each highstand unit is cut by an exposure surface where its top was dissolved, with no layers from the exposed steps. The rate, 100 mm/ka, lies in the 50-120 mm/ka calculated for Middle Caicos (Mylroie and Mylroie 2016, GSA Annual Meeting, poster); Guam gives about 50 mm/ka (Mylroie and Mylroie 2017, doi 10.1144/SP466.2), with which this run would dissolve 8 m and end 21.6 m thick. The 20 m sea-level swings are smaller than the glacial ones of the Pleistocene (about 120 m).

Run (from `SedArch_Python_GUI_v2`):

```bash
python -m sedarch examples/41_karst_cycle_platform/run.toml
```

The result is written to `examples/41_karst_cycle_platform/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 41_karst_cycle_platform` prints the measures to compare with the analog.
