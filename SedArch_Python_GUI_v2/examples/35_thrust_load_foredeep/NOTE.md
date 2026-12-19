# Thrust-load foredeep: a flexural foreland basin

**Setting.** A thrust ramp (dip 30, 2 m/ka of slip) lifts a sheet 4 km wide at 1 m/ka into a range over 500 ka; the thickened crust is a load (2600 kg/m3) on a thin elastic plate (Te 500 m), which bends down under and in front of the range; rivers cut the range by stream power and fill the foredeep, and the sea floods it.

**Nearest analog.** flexural foreland basins in front of growing thrust belts: the Ebro basin (Pyrenees), the Swiss Molasse (Alps) and the Ganges foredeep (Himalaya), at a small scale.

**What to check.** The log gives 0.5 m of uplift per m of slip over the sheet (x = 1-5 km) and lists the structural uplift density 2600 kg/m3 for the flexure. The plate bends down by up to about 200 m under the range (x = 3 km, y = 5 km), about 135 m at the thrust front, fading eastward to nothing at x = 13 km with a slight bulge (about 3 m up) beyond (summary: flexural deflection at the end, positive down; less toward the north and south ends of the grid, where the load stops). The range still rises to about 390 m. The foredeep in front of it sinks below sea level, the shoreline steps back about 3.6 km to the thrust front (mean x = 8.9 to 5.3 km), and the debris of the range (about 3.8 km3 eroded) fills it with a wedge that thickens toward the front: about 200 m of gravel and sand at its foot, thinning to about 10 m of mud 4 km out (west-east section at y = 5 km); a river keeps a gap through the range near y = 4 km, and the hinterland trough behind the range fills with up to about 75 m.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/35_thrust_load_foredeep/run.toml
```

The result is written to `examples/35_thrust_load_foredeep/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 35_thrust_load_foredeep` prints the measures to compare with the analog.
