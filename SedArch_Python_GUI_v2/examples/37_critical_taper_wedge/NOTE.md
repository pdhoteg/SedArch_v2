# Critical-taper wedge: thrusts that break forward in turn

**Setting.** Three thrusts 2.5 km apart over a detachment at 1.5 km depth (dip 30, 2 m/ka of slip each when active) take the shortening one at a time: a new thrust starts in front of the wedge when its surface slopes at the critical taper (3 degrees) from its highest crest to the next thrust, an inner thrust slips out of sequence when the wedge is below it; rivers erode the wedge and fill the foreland.

**Nearest analog.** forward-breaking thrust wedges with out-of-sequence thrusting, such as the Taiwan foothills and the sub-Andean belt of Bolivia, at a small scale.

**What to check.** The log reports when each thrust starts (in sequence, from west to east: the middle one at 150 ka and the eastern one at 360 ka, each once the wedge reaches the critical taper of 3 degrees) and when an inner one slips out of sequence to build the wedge back up (the western one from 160 ka, the middle one from 370 ka). The crests rise in turn, the inner ones highest (about 330-410 m at the end, the frontal one about 150 m), and the surface of the wedge from x = 3 to 9 km keeps close to the critical taper (about 3 degrees). The FAULT_THROW of each step shows which thrust slipped (structure_analysis.py lists where the largest throw is through time). The rivers cut the crests (EXHUMATION up to about 350 m) and the debris fills the lows between the sheets and the foreland in front of the active thrust.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/37_critical_taper_wedge/run.toml
```

The result is written to `examples/37_critical_taper_wedge/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 37_critical_taper_wedge` prints the measures to compare with the analog.
