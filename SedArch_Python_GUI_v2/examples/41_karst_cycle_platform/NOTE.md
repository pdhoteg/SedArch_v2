# Karst cycle platform: exposure surfaces on a carbonate platform

**Setting.** Carbonate growth on a flat-topped platform under glacial sea-level cycles (20 m swings every 40 ka, rising 10 m in 200 ka); each lowstand exposes the platform top, where rain dissolves the carbonate at 0.1 m/ka (0.5 m of insoluble cover would seal it, but the grown carbonate is pure and leaves no residue).

**Nearest analog.** Pleistocene of the Bahamas and Florida Keys (stacked highstand units separated by karstified exposure surfaces and terra rossa).

**What to check.** Five exposure periods of about 30 ka (EXPOSURE_MAP), one per lowstand, from 14-44 ka to 172-200 ka; the margin and slope (x > 10.5 km) stay under water. Each period dissolves about 3 m of the platform top (KARST_MAP), 15 m in all, 1.7 km3 against 4.5 km3 grown (budget row "karst"). Most of it is grown again in the next highstand, so the platform ends only about 3 m thinner (20 m of carbonate against 23 m without [karst]); in the section each highstand unit is cut by an exposure surface where its top was dissolved, with no layers from the exposed steps.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/41_karst_cycle_platform/run.toml
```

The result is written to `examples/41_karst_cycle_platform/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 41_karst_cycle_platform` prints the measures to compare with the analog.
