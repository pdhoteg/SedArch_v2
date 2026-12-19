# Detachment fold growth strata: a fold rising in a delta front

**Setting.** Shortening of 1 m/ka over a detachment at 1.5 km depth folds the shelf into an anticline 6 km wide that plunges to the north and south; two deltas build out from the west toward and over the growing fold.

**Nearest analog.** growth strata over detachment folds of the Niger Delta toe and of the Zagros (Dezful embayment).

**What to check.** The log gives 0.5 m of crest uplift per m of shortening (1.5 km depth / 3 km half-width) at the fold centre, less toward its ends. The crest rises about 50 m in 100 ka at the centre and emerges as an island (final surface); the deltas are held back behind the fold: up to about 8 m of layers thicken into the syncline west of it (x = 3-7 km) and thin and onlap onto the rising limb (growth strata, west-east section at y = 5 km); the crest gets no deposit and its flanks are reworked into strips of sand and gravel; mud reaches the deeper water east of the fold around its plunging ends (south-north section at x = 9 km: the fold dies out to the north and south).

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/33_detachment_fold_growth/run.toml
```

The result is written to `examples/33_detachment_fold_growth/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 33_detachment_fold_growth` prints the measures to compare with the analog.
