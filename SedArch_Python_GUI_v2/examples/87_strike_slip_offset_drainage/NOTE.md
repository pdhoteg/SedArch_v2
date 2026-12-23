# Strike-slip offset of a drainage net

**Setting.** A bajada sloping 4 % south is cut by eight gullies 3 m deep and 400 m apart; an east-west dextral strike-slip fault crosses it at y = 1 km, and the north block moves east at 34 m/ka ([[horizontal_motion]], 340 m in 10 ka, the late Holocene slip rate of the San Andreas fault at Wallace Creek, 33.9 mm/a; Sieh and Jahns 1984) while the rivers (1 m/a of rain) and soil creep work the surface in 0.25 ka steps.

**Nearest analog.** Offset and beheaded channels along the San Andreas fault at Wallace Creek, Carrizo Plain (Sieh and Jahns 1984).

**What to check.** check_examples.py measures the offset of the gullies by cross-correlation and follows the steepest descent from each upstream gully across the fault at each step, and draws offset.png. The gullies 400 m north of the fault are offset 340 m, the slip of the run, and those south of it not at all: the columns move whole. For the first 0.75 ka (26 m of offset, about the width of a gully) the upstream gullies still drain down their own offset lower reaches; from 1 ka they mostly end against the fault in pits (the interfluves moved in front of them act as shutter ridges) and one by one cut straight across, all of them from 4.25 ka (144 m of offset); the beheaded lower reaches are left dry. Wallace Creek kept its offset channel until about 240 m of offset before it cut straight across, 3.8 ka ago, and the new channel is now offset about 130 m (Sieh and Jahns 1984): the gullies here are shallower (3 m) than Wallace Creek, so they are captured sooner.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/87_strike_slip_offset_drainage/run.toml
```

The result is written to `examples/87_strike_slip_offset_drainage/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 87_strike_slip_offset_drainage` prints the measures to compare with the analog.
