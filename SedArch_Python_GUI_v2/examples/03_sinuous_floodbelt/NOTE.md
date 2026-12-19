# Sinuous floodbelt: a suspended-load river on a low plain

**Setting.** One large mud-rich river, weak reworking, subsidence.

**Nearest analog.** Lower Mississippi alluvial valley, USA.

**What to check.** Meander belt about 1-2 km wide and 2-3 m thick, sand ribbons and point-bar sands in floodplain mud, mud > 50 % of the fill, the belt aggrading and shifting by avulsion.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/03_sinuous_floodbelt/run.toml
```

The result is written to `examples/03_sinuous_floodbelt/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 03_sinuous_floodbelt` prints the measures to compare with the analog.
