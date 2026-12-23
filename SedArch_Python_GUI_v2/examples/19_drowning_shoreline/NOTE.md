# Drowning shoreline: transgression

**Setting.** 60 m rise, fast at first, with modest supply.

**Nearest analog.** Holocene transgression of the US mid-Atlantic shelf.

**What to check.** Shoreline moves landward, backstepping retrogradational sands, thin transgressive lag and offshore mud drape over the shelf.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/19_drowning_shoreline/run.toml
```

The result is written to `examples/19_drowning_shoreline/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 19_drowning_shoreline` prints the measures to compare with the analog.
