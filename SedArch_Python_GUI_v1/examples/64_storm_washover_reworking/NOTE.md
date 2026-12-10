# Storm washover sheets reworked by a rising sea

**Setting.** Storm surges every 2 ka ([highEnergyEvents], 2 m above sea level at the shore, Froude 0.6, 300 m inland) take 0.02 m from the shoreface down to 5 m and lay thin sand sheets on the coastal plain while sea level rises 0.1 m/ka; as the shore moves landward the older sheets drown and the later surges erode them again from the shoreface.

**Nearest analog.** washover sheets of transgressive barrier coasts (Donnelly et al. 2006) and the preservation question of tsunami and storm deposits (Szczucinski 2012).

**What to check.** The log ends with the high-energy totals: 20 surges took 35000 m3 from the shoreface and laid it all on the land. The shoreline moves from 0.3 to 0.84 km as the sea rises 4 m. Each surge lays 6 to 12 m3 per metre of coast (more as the shoreface grows); of the sheets of the first 20 ka only 16 % is still there at the end, because the rising sea brings them into the shoreface that the later surges erode, while 76 % of the sheets of the last 20 ka is kept; 52 % of all the sand laid is preserved. The last sheet lies 0.84-1.0 km from the west edge and is up to 0.20 m thick.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/64_storm_washover_reworking/run.toml
```

The result is written to `examples/64_storm_washover_reworking/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 64_storm_washover_reworking` prints the measures to compare with the analog.
