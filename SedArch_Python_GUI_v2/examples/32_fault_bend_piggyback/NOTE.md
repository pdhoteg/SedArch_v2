# Fault-bend piggy-back basin: a thrust sheet over a ramp

**Setting.** A thrust sheet slides east (8 m/ka) from a lower flat at 2 km depth up a 25 degree ramp onto an upper flat at 400 m depth that runs on under the foreland; the ground passing over the ramp rises (fault-bend fold) and the sheet carries it, with the basin on its back, toward the foreland; two rivers from the hinterland cross the fold.

**Nearest analog.** piggy-back (thrust-top) basins of the south-central Pyrenees (Ager and Tremp basins on the Montsec sheet) and the Pine Mountain thrust sheet, Appalachians.

**What to check.** The log gives 0.42 m of uplift per m of slip (sin 25) between the surface ends of the two axial surfaces, 0.9 to 4.7 km west of the trace (x = 1.3 to 5.1 km), none elsewhere. The sheet moves 800 m east in 100 ka (lateral offset of the base 0.8 km, up to 1 km where a column is stretched at the front of the ramp): the ground lifted over the ramp is carried off it, so a flat-crested anticline about 340 m high forms between a back limb at x = 1.3-2 km and a forelimb pushed east to x = 5-6 km (west-east section at y = 5 km). The rivers cross the rising fold and build deltas on the sheet in front of it (the piggy-back basin, carried east with the sheet); the eroded forelimb sheds an apron up to about 65 m thick at its foot, and thin strips of deposit cling to the back limb.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/32_fault_bend_piggyback/run.toml
```

The result is written to `examples/32_fault_bend_piggyback/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 32_fault_bend_piggyback` prints the measures to compare with the analog.
