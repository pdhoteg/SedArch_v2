# Outwash plain and loess blanket: dust downwind of a lake

**Setting.** A west wind of 15 m/s at 10 m blowing 7 % of the time (drift potential 1021 vector units; Kok et al. 2012, Fig. 3.4) deflates an outwash plain of loose granules, sand and silt for 10 ka in 0.5 ka steps; the saltating sand (Kawamura 1951, C = 2.78) is caught by a lake, the silt goes up as dust (sandblasting efficiency 1e-4 1/m) and settles downwind over L = U 2 eps/w^2 (Tsoar and Pye 1987, eps = 1 m2/s) on an upland of rock the wind cannot lift (base_fractions maps: the plain loose sediment, the upland cobbles). Each step is classed by its environment.

**Nearest analog.** Loess blankets downwind of glacial outwash plains, separated from the sand by a valley or lake (Pye 1995; Tsoar and Pye 1987).

**What to check.** The loess blanket: the plain loses its silt in the first 1 ka, the lake takes 2.46 km3 (75 % sand) and the upland 0.49 km3 of loess, 1.07 m at 41 km thinning to 0.08 m at 71 km, an e-folding length of 15 km between the travel lengths of the two silts (L = 5.8 km for 0.03 mm and 92 km for 0.015 mm; Tsoar and Pye 1987); 0.33 km3 of dust leaves the grid.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/86_outwash_loess_blanket/run.toml
```

The result is written to `examples/86_outwash_loess_blanket/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 86_outwash_loess_blanket` prints the measures to compare with the analog.
