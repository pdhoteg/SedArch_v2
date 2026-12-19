# Imported fault interpretation: a half-graben from interpreted traces and horizons

**Setting.** A half-graben on a grid placed in UTM coordinates and turned 20 degrees; its three normal faults are read from interpretation exports (a Petrel-style CSV of fault traces, an X Y Z file of fault sticks separated by 999 rows) and the base of the soft pre-rift cover from a depth horizon of scattered points; the footwall is cut by stream power, faster in the cover than in the rock under it, and an axial river fills the basin.

**Nearest analog.** half-graben basins built from seismic interpretation, as the Viking Graben tilted fault blocks (North Sea) and the Gulf of Corinth rift.

**What to check.** The log lists what was imported: the cover base (4712 points, resampled on the turned grid), F1 and F2 from faults.csv (5 and 3 points) and line 1 of fault_sticks.xyz (2 points; the second stick is not used). The border fault lowers its hanging wall by up to 45 m and lifts the footwall by 6 m; the half-graben fills with up to 49 m of mostly muddy deposit (0.82 km3) while stream power cuts the footwall, through the soft cover first: the cover is the rock at the top on 79 km2 at the end. check_examples.py reads the interpretation files again, places them on the grid as SedArch does (origin 612000, 4210000, turned 20 degrees) and finds the uplift stepping down across each imported trace within about 40 m of it on average (at most 85 m, under one cell; 63 profiles), and the cover at the surface at the start exactly where the ground is above the base resampled from the depth points (100 % of the nodes). imported.png shows the fault motion with the traces and the rock under the deposit at the end.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/59_imported_fault_interpretation/run.toml
```

The result is written to `examples/59_imported_fault_interpretation/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 59_imported_fault_interpretation` prints the measures to compare with the analog.
