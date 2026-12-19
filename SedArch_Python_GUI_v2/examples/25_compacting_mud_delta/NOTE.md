# Compacting mud delta: a muddy delta sinking under its own weight

**Setting.** Mud-rich river delta on a slowly subsiding shelf, its muds compacting as they are buried.

**Nearest analog.** Mississippi River delta plain, Louisiana (subsidence by compaction of Holocene muds).

**What to check.** Mud-rich delta (about 75 % mud) about 10 m thick across the subsiding shelf and up to about 19 m in a lobe 2-4 km off the old shoreline; the shoreline builds about 1 km out at the river mouth, 0.2 km on average. Horizons sink after they form where mud thickens over them, by up to about 2 m (summary: horizon lowering by compaction); the surface budget of the run shows compaction taking about 4 % of the net deposit (0.023 of 0.60 km3). The rates are far below the mm/a of the Holocene Mississippi delta plain, whose muds were laid down much faster.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/25_compacting_mud_delta/run.toml
```

The result is written to `examples/25_compacting_mud_delta/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 25_compacting_mud_delta` prints the measures to compare with the analog.
