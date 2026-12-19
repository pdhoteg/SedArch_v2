# Salt withdrawal minibasins: a delta sinking into salt

**Setting.** Two rivers build a delta over a salt layer 600 m thick; the load of the delta drives the salt away from under it (withdrawal minibasins) toward three spots with a thin roof, which rise as diapirs.

**Nearest analog.** northern Gulf of Mexico salt basin (Pliocene-Pleistocene minibasins); Lower Congo Basin, Angola.

**What to check.** The salt (SALT_THICKNESS, 65.7 km3, the same at the end) flows toward the three thin-roofed spots, which rise as diapirs: 31 m in the first 50 ka and 82-90 m in 200 ka (about 0.45 m/ka; TECTONICS), domes about 1.5 km wide whose crests come up from 24-32 m to 0-4 m below the sea; there the roof is stripped (SALT_ROOF 0) and the salt, up to 690 m thick, reaches the floor. Rim synclines 9-15 m deep ring them and hold the thickest deposit (12-15 m), with the older layers arched over the domes. The delta lobe (x = 5-9 km) sinks 5 m on average (up to 10 m) and keeps 4.8 m of sediment, against 3.2 m without the salt, and the salt edge (x = 4.5-5 km) sinks into an 8 m trough filled with 4.5 m (1.5 m without salt). The run keeps 0.46 km3 of deposit, 0.30 km3 without the salt. The salt thins to no less than 500 m (no welds).

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/45_salt_withdrawal_minibasins/run.toml
```

The result is written to `examples/45_salt_withdrawal_minibasins/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 45_salt_withdrawal_minibasins` prints the measures to compare with the analog.
