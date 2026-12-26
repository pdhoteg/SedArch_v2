# Longshore spit: drift-built spit at a coastal corner

**Setting.** River in the south, oblique swell from the east-south-east driving a longshore current to the north; the coast steps back west into a 15 m deep bay north of y = 6 km; sandy coastal plain.

**Nearest analog.** Sandy Hook spit, New Jersey.

**What to check.** Sand leaves over the edges and none comes in (the default), so the only new sand is that of the small river. The shoreline in the south holds its place while the shoreface below it is worn by up to about 12 m; the sand is laid down deeper, most of it 25-45 m deep: a belt along the southern coast up to some 20 m thick and a lobe round the corner, at y = 5.5-7 km, up to some 24 m thick. The longshore current reaches 0.9 m/s in the first step and fades along most of the coast as the shoreface deepens. No spit grows across the bay mouth: that takes much more sand from beyond the south edge. [wave_currents] south_inflow gives such a supply (m3/s of each sediment) or, with "continues", sand without a limit, which in steps of 0.02 ka builds a shoal across the bay to the north edge within 60 years.

Run (from `SedArch_Python_GUI_v2`):

```bash
python -m sedarch examples/22_longshore_spit/run.toml
```

The result is written to `examples/22_longshore_spit/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 22_longshore_spit` prints the measures to compare with the analog.
