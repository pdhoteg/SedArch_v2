# Blind thrust fold: fault-propagation fold with growth strata

**Setting.** A blind thrust (dip 30, tip 1.2 km deep) folds the plain above it by trishear (apex 60 degrees); the tip propagates upward twice as fast as the slip (P/S 2); two rivers from the upland cross the growing fold.

**Nearest analog.** Wheeler Ridge fault-propagation fold (San Joaquin Valley, California) and the growth strata of Sant Llorenc de Morunys (south Pyrenees).

**What to check.** No surface break: the log gives at most 0.35 m of uplift per m of slip. After 200 m of slip the fold crest at x = 7.5 km stands about 70 m higher, the backlimb falls off westward and a forelimb about 2.5 km wide drops to the foreland (west-east section at y = 5 km); the tip rises from 1.2 to 1.0 km, which steepens the forelimb. The fold plunges to the north and south (elliptical taper, south-north section at x = 8 km). The rivers are ponded behind the fold: a backlimb basin with up to about 10 m of gravel, sand and mud at x = 3-6 km; the crest is bare or eroded, a thin coarse strip lies on the upper forelimb and little sediment reaches the foreland.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/30_blind_thrust_fold/run.toml
```

The result is written to `examples/30_blind_thrust_fold/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 30_blind_thrust_fold` prints the measures to compare with the analog.
