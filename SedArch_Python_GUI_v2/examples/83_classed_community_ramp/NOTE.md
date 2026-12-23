# Classed community ramp: ramp zones and facies assemblages

**Setting.** The three interacting producer communities of the Mola de Xert ramp (example 78; Bitzer and Salas 2001, Table 2) with each step classed by its environment: the coral boundstone builds reefs, and the ramp is inner ramp above the effective fair-weather wave base, mid ramp down to the effective storm wave base and outer ramp below it (Burchette and Wright 1992, Table 1), the bases of an epeiric-neritic basin (8 and 30 m, Immenhauser 2009, Table 1), slope where the sea floor is steeper than 1 degree and basin beyond. Facies assemblages follow the rules of Clavera-Gispert et al. (2017): a producer's grains over 40 % (orbitolines, the benthic foraminifera, 35 %), within the environments where they grow ([[facies]] environments).

**Nearest analog.** Lower Aptian Mola de Xert carbonate platform, Maestrat Basin, Iberian Chain (Bitzer and Salas 2001; Salas and Martin-Closas 1991): basinal marls, an orbitoline and green-algae lime-mud ramp, a 5-10 m coral boundstone and rudist floatstones with much lime mud; interacting carbonate producers on a ramp (Clavera-Gispert et al. 2017).

**What to check.** The ramp zones follow the effective wave bases: at the first step the mid ramp lies at 13.0-30.0 m and the outer ramp from 30.0 m; over the run the producers keep the platform top 0.5 m deep (inner ramp, 63 % of the node-steps), the mid ramp 16-29 m, the outer ramp 33-75 m and the basin 66-115 m beyond the slope (29 %). Corals lie 80 % in reef, rudists 97 % in the inner ramp, orbitolines 38 % in the mid ramp and 33 % on the slope, the zonation of Bitzer and Salas (2001) and Clavera-Gispert et al. (2017). The facies by the 40 % rules: lime mudstone 65 %, marl 14 %, orbitoline packstone 12 %, coral boundstone 9 %; no rudist floatstone, as the lime mud is 60 % of the inner ramp (the rudists never reach 40 %). `check_examples.py` prints the classes, the facies and facies.png.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/83_classed_community_ramp/run.toml
```

The result is written to `examples/83_classed_community_ramp/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 83_classed_community_ramp` prints the measures to compare with the analog.
