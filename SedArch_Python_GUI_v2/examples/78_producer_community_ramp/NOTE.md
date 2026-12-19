# Producer community ramp: orbitolines, corals and rudists

**Setting.** Three producer communities with the published parameters of the Mola de Xert platform (Bitzer and Salas 2001, Table 2) settle a ramp from 2 to 75 m of water that subsides 0.1 m/ka for 600 ka under a constant sea level, with a steady clay rain of 1.7 cm/ka ([pelagic], none at the sea surface, all below 1 m). Each community grows logistically with a growth rate that falls linearly with depth to 55 m (orbitolines and green algae, 1 m/ka of grains and 0.2 m/ka of lime mud at full population), 25 m (corals, 5 and 0.2 m/ka, harmed by lime mud) and 15 m (rudists and green algae, 3 and 6 m/ka); corals and rudists crowd out the orbitolines and rudists the corals ([paleoEnvironment]).

**Nearest analog.** Lower Aptian Mola de Xert carbonate platform, Maestrat Basin, Iberian Chain (Bitzer and Salas 2001; Salas and Martin-Closas 1991): basinal marls, an orbitoline and green-algae lime-mud ramp, a 5-10 m coral boundstone and rudist floatstones with much lime mud.

**What to check.** The producers fill the ramp to sea level wherever it started above about 52 m (67 % of the ramp is within 1 m of sea level after 600 ka); deeper, only the clay rain falls (10.2 m), so a steep platform margin builds at about 11 km. Each community is most of the deposit where its published depth range puts it: orbitolines 36 % at 45-50 m of starting depth, corals 15 % at 20-25 m, rudists 31 % at 0-5 m; lime mud is 39-61 % of the carbonate deposit. The deepest column built by the producers (50.8 m at 10.7 km) is orbitolines (72.4 m) under rudists with lime mud (37.8 m, from 300 ka), the order of the Mola de Xert succession; the coral boundstone is a thin band there and thickens landward (environment.png). Volumes (km3): orbitolines 1.49, corals 0.78, rudists 2.02, lime mud 4.37, clay 1.12

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/78_producer_community_ramp/run.toml
```

The result is written to `examples/78_producer_community_ramp/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 78_producer_community_ramp` prints the measures to compare with the analog.
