# Exposed factory cycles under two-period eustasy

**Setting.** Three carbonate factories of Burgess (2013, Table 2: 0.5, 0.4 and 0.1 m/ka, k 0.8, 0.1 and 0.005 1/m, surface light 2000 and saturation 300) on 50 x 50 cells starting 2 m deep; the relative sea level rises 0.05 m/ka (subsidence) with eustatic sinusoids of 20 m over 500 ka and 5 m over 150 ka, for 1000 ka; dry nodes are dormant and get their factory back when they flood, each factory is barred below the depth where its light factor falls to 1e-6, production falls from 1 at 4 like neighbours to 1/7 at 10 (as the CarboCAT code), and the grid wraps.

**Nearest analog.** Model Run 2 of CarboCAT (Burgess 2013, Computers & Geosciences 53, 129-140, Sect. 2.8.2 and Table 3): catch-up growth on rising limbs, water 15 to 35 m deep at the end, laterally discontinuous exposure surfaces, stratigraphic completeness 0.42 and progradation/aggradation ratio 0.10.

**What to check.** The log lists the factories (each with its light depth limit: euphotic 19.6 m, oligophotic 157.1 m, aphotic 3142.5 m, and its neighbour production 4/4/10) and ends with the volume of each: euphotic 0.008, oligophotic 0.748, aphotic 0.061 km3. check_examples.py counts the measures of Table 3 of Burgess (2013) as the CarboCAT code does and draws cycles.png (the facies laid at x = 2.5 km through time with the sea level, the water depth at the end). All the dry nodes keep their factory while dry and grow nothing, and no factory holds a node below its light limit. Through the run the platform grows in catch-up: the water at the end is 3.1 to 29.6 m deep (mean 15.0; Burgess: 15 to 35 m). The two large falls (286 and 398 ka) expose the whole platform; the fall at 862 ka exposes 0.98 of it and the one at 743 ka none, so the late exposure surfaces are discontinuous, as Burgess describes. The stratigraphic completeness (wet and held steps) is 0.29 (Burgess: 0.42) and the progradation/aggradation ratio 0.059 (Burgess: 0.10): the same kind of strata, aggradational and full of hiatuses, but with fewer depositional steps and fewer facies changes. Known differences from the CarboCAT code: it moves the automaton and grows at the water depth of the end of the step (one Euler step), here the start of the step with the growth integrated over it; a reflooded node keeps its factory for one step there before the rules apply, here the rules apply at once; and the random start differs. No number was tuned to close the gap.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/93_exposed_factory_cycles/run.toml
```

The result is written to `examples/93_exposed_factory_cycles/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 93_exposed_factory_cycles` prints the measures to compare with the analog.
