# Scree apron: coalescing alluvial fans at a range front

**Setting.** Ephemeral floods from three canyons, no sea.

**Nearest analog.** Death Valley range-front fans (e.g. Hanaupah, Badwater), California.

**What to check.** Fan radius 2-6 km, surface slope 1-5 % falling away from the apex, gravel at the apex fining to sand and mud at the toe, fans merging into a bajada.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/01_scree_apron/run.toml
```

The result is written to `examples/01_scree_apron/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 01_scree_apron` prints the measures to compare with the analog.
