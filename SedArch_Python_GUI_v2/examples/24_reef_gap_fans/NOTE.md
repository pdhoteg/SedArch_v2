# Reef gap fans: fringing reef cut by fan deltas

**Setting.** Arid coast with a steep range, a gravelly piedmont and a shallow reef platform along the shore; two catchments in the range shed sheet floods that build fan deltas at y = 2.5 and 7.5 km; carbonate grows on the platform where the water is clear, less where the fans bring in sediment.

**Nearest analog.** Fringing reefs of the Gulf of Aqaba between Eilat and Nuweiba, with gaps at the wadi fan deltas.

**What to check.** A reef 30 to 45 m thick grows to sea level between and beyond the fans and builds the edge of the platform about 0.4 km seawards; opposite each fan there is a gap about 2.7 km wide with less than 10 m of carbonate, filled by up to 15 m of sand and gravel from the fan. The water off the fans is turbid (TURBIDITY_MAP 0.05-0.10 m/ka after 20 ka; the reef stops growing at 0.02) and clear between them (0.004-0.006). The reef grows fastest in the first steps and slows as it reaches sea level. Steps of 4, 1 and 0.5 ka change the bed by 2 to 3 % of its change and the gaps from 2.3 to 3.0 km. In nature: fans form at the wadi mouths of this coast, and a reef near Eilat ends abruptly at a fan-like bulge of pebbles (Shaked et al. 2002, EGU Stephan Mueller Spec. Publ. Ser. 2, 105-111); no measured width of a gap was found to compare with. Limits: sea level stays the same for 100 ka, which it did not in nature, so the reef has no drowned or exposed terraces; the catchments lose 24 m on average (0.24 m/ka, ASSUMED through sed_factor, not measured); the shore moves about as far seawards at the fans as between them, so the fans do not stand out as bulges.

Run (from `SedArch_Python_GUI_v2`):

```bash
python -m sedarch examples/24_reef_gap_fans/run.toml
```

The result is written to `examples/24_reef_gap_fans/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 24_reef_gap_fans` prints the measures to compare with the analog.
