# Trishear folded layers: a blind thrust folds a carbonate platform

**Setting.** A carbonate platform keeps up with a fast sea-level rise for 150 ka (pre-growth beds, about 150 m); then a blind thrust (dip 30, 2 m/ka, upper tip 400 m deep, apex 60 degrees, P/S 1) folds it by trishear for 100 ka while the platform keeps growing over the fold; the buried layers move with the displacement at their own depth (fold_layers), so the older beds, nearer the tip, fold more tightly than the surface and the growth strata.

**Nearest analog.** fault-propagation folds with growth strata such as the Sant Llorenc de Morunys fold (south Pyrenees) and the folded carbonate platforms of the Zagros.

**What to check.** The log reports the folding of buried layers. The platform keeps up with the sea-level rise: about 150 m of pre-growth beds (0-150 ka). In the west-east section at y = 5 km the horizons are folded over the tip, and the older the horizon the steeper and narrower its forelimb: about 23.5 degrees over 100 m for the oldest, 15 degrees over 200 m in the middle of the pre-growth beds, about 10 degrees in the growth strata and 8.4 degrees at the surface (structure_analysis.py with --x 6 12). With fold_layers = false all pre-growth horizons keep one forelimb (14 degrees over 200 m). The growth strata (150-250 ka) thin from about 30 m off the fold to 0-2 m over the crest, which grows up to sea level. HORIZON_SHIFT holds how far each horizon moved apart from the surface: up to about 40 m on the forelimb.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/38_trishear_folded_layers/run.toml
```

The result is written to `examples/38_trishear_folded_layers/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 38_trishear_folded_layers` prints the measures to compare with the analog.
