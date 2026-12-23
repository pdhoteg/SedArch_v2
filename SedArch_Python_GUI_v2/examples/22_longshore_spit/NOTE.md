# Longshore spit: drift-built spit at a coastal corner

**Setting.** River in the south, oblique swell from the east-south-east driving a longshore current to the north; the coast steps back west into a 15 m deep bay north of y = 6 km; sandy coastal plain.

**Nearest analog.** Sandy Hook spit, New Jersey.

**What to check.** Longshore current of 0.5-1.5 m/s along the shoreface carrying sand north (drift from beyond the south edge feeds it, listed as brought in by the run); the shoreline in the south holding its place, with sand shoals and small islets built by the drift near the south edge; at the corner the drift runs on into the bay as a spit growing about 4 km north across the bay mouth, sandy on its seaward side, with mud behind it and the deeper bay beyond. The spit stays a few metres under water, as the current is strongest in the shallowest water (a model effect).

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/22_longshore_spit/run.toml
```

The result is written to `examples/22_longshore_spit/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 22_longshore_spit` prints the measures to compare with the analog.
