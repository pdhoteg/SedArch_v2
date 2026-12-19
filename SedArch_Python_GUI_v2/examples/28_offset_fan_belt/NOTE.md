# Offset fan belt: river fans carried along a strike-slip fault

**Setting.** Two rivers cross a dextral strike-slip fault at the foot of an upland; the eastern block, with the fans built on it, moves south past the western block (20 m/ka, 2 km in 100 ka); the sediment columns move with the blocks.

**Nearest analog.** alluvial fans offset along the Dead Sea Transform (Arava valley) and streams offset by the San Andreas fault (Carrizo Plain).

**What to check.** No vertical motion on the straight fault (fault subsidence 0): the blocks only slide, and the log budget shows the lateral motion. Each block carries its columns 1 km, the eastern one south and the western one north: the base is offset by -1 to 1 km in y and none in x, the mid-run layer by half that (summary: lateral offset). The rivers leave the upland at the fault; their fans are dragged south with the eastern block while new fans build at the river exits, so the deposit (about 0.30 km3, up to about 14 m thick) forms a belt stretched along the fault (south-north section at x = 5.5 km) rather than two round fans, with a sharp seam at the fault where the layers of the two blocks meet. Where a block moves in over the grid edge (south-west, north-east) the edge columns are copied in.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/28_offset_fan_belt/run.toml
```

The result is written to `examples/28_offset_fan_belt/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 28_offset_fan_belt` prints the measures to compare with the analog.
