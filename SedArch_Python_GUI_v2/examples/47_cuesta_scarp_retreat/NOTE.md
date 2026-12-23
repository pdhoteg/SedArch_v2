# Cuesta scarp retreat: rivers cutting layered rock

**Setting.** A coastal upland rises in the west (0.2 m/ka at the west edge, nothing from x = 10 km) over 500 ka while rain (1 m/a of runoff) cuts it by stream power; the rock under it is four layers dipping 3 % east, two weak shales (4 x the erodibility, shedding mud) and two hard sandstones (0.15 x, shedding sand), set by [[bedrock_unit]] base maps; the layers stay fixed in the rising rock, so the rivers strip them one after the other and the scarps of the sandstones retreat down the dip.

**Nearest analog.** cuestas and retreating escarpments of gently dipping layered rock, such as the Book Cliffs and the Grand Staircase of the Colorado Plateau (Utah) and the Cotswold and Chiltern escarpments of southern England.

**What to check.** BEDROCK_UNIT_MAP shows the outcrop belts: the upper shale over most of the land at first, then the upper sandstone, the middle shale (from about 100 ka) and the lower sandstone (from about 250 ka) come out in the west as the land is cut down. The scarp at the top of the lower sandstone (the east edge of the middle shale) moves east from x = 1.8 to 4.6 km between 100 and 500 ka: it retreats down the dip. Against a run without the units (the same input with no [[bedrock_unit]]), the sandstone outcrops end steeper (mean slope 33 against 24 m/km on the upper, 68 against 54 m/km on the lower sandstone), the middle shale gentler (22 against 36 m/km), and the hard rock holds the crest at 142 m against 119 m. The debris fills the sea (the coast moves from x = 11 km to the east edge), and the shales shed mud: the fill (x = 11-16 km) is 7 % gravel and 36 % mud against 33 % gravel and 14 % mud without the units. Stream power lowers the land by 9.2 km3; most of the debris (7.5 km3) is carried off the grid.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/47_cuesta_scarp_retreat/run.toml
```

The result is written to `examples/47_cuesta_scarp_retreat/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 47_cuesta_scarp_retreat` prints the measures to compare with the analog.
