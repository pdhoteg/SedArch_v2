# Tsunami sand sheet: sensitivity ensemble

**Setting.** The sand sheets of tsunami_sand_sheet in a Morris ensemble (40 members) over the Froude number (0.5-1.5), the flow depth at the shore (3-6 m), the run-up distance (300-700 m) and the shoreface source (0.006-0.024 m per event).

**Nearest analog.** the sensitivity studies of tsunami sediment models (Jaffe and Gelfenbaum 2007; Tang and Weiss 2015).

**What to check.** The members are written to output/ensemble. The sand on the land (land_volume_km3) depends on the shoreface source only (all of it is laid down). The source also sets the sheet thickness, near the shore (mu* 0.48 m over its whole range, against 0.07 for the flow depth and the Froude number and 0.04 for the run-up distance) and 300-400 m inland (0.047, then the run-up distance 0.034 and the flow depth 0.028). The share of coarse and medium sand 300-400 m inland is set by the Froude number (0.20) and the flow depth at the shore (0.20), much less by the run-up distance (0.05): deeper and faster flows carry the coarse grains further inland, so in this model the grain size of the distal sheet, not its thickness, records the flow.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch --ensemble examples/65_tsunami_sensitivity_ensemble/ensemble.toml
```

The members are written to `examples/65_tsunami_sensitivity_ensemble/output/ensemble/` (`members.csv`, `sensitivity.csv`). `python examples/check_examples.py 65_tsunami_sensitivity_ensemble` prints the measures to compare with the analog.
