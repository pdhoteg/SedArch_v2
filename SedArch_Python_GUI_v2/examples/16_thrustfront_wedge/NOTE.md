# Thrust-front wedge: foreland basin in front of a thrust

**Setting.** Reverse fault uplift, flexural subsidence, transverse rivers.

**Nearest analog.** South-Pyrenean foreland (Tremp-Graus basin), Spain.

**What to check.** Uplifted hanging wall shedding coarse fans, asymmetric foredeep wedge thickest next to the thrust front, fining and thinning toward the foreland.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/16_thrustfront_wedge/run.toml
```

The result is written to `examples/16_thrustfront_wedge/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 16_thrustfront_wedge` prints the measures to compare with the analog.
