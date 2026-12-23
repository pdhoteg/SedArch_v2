# Incised valley fill: cut at lowstand, filled at rise

**Setting.** 75 m fall, long lowstand, 80 m rise.

**Nearest analog.** Gironde estuary incised valley, France.

**What to check.** During the fall the river cuts a valley about 1 km wide and 5-8 m deep across the exposed shelf and feeds a thick sandy lowstand wedge (up to about 20 m) below the shelf edge; as sea level rises the valley fills with sand at the base and estuarine to marine mud above, partly filled as in the Gironde today.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/21_incised_valley_fill/run.toml
```

The result is written to `examples/21_incised_valley_fill/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 21_incised_valley_fill` prints the measures to compare with the analog.
