# Delta supply ensemble: what moves the shoreline

**Setting.** A river delta on a subsiding shelf (the base run) run 40 times by an ensemble file (Morris method, 8 trajectories): sand supply, subsidence rate, sea level at the end and dispersion vary; measures: shoreline position, delta volume, sand fraction, net-to-gross at a well on the delta front and offshore mud.

**Nearest analog.** Supply versus accommodation in shelf deltas (the shoreline-trajectory controls of the Holocene Rhone and Ebro deltas); sensitivity studies of forward models.

**What to check.** members.csv holds the four values and five measures of each member, sensitivity.csv the Morris mu* (mean of the absolute elementary effects, in measure units per whole range), mu and sigma. Sea level controls the shoreline: mu* 6.6 km over the 40 m range (mu negative: a fall moves it out), from 1.6-2.1 km at +20 m to 5.2-13.4 km at -20 m, where the shelf is laid bare (forced regression); then subsidence (0.86 km), sand supply (0.36 km) and dispersion (0.21 km, landward when stronger). Sand supply controls the sand fraction (mu* 0.18: 0.15-0.19 at 9.82e-06 m3/s, 0.34-0.35 at 4.91e-05 m3/s; the others below 0.02) and the delta volume (0.15 km3; dispersion 0.11 km3, more erosion of the upland); sea level the offshore mud (1.7 m). Net-to-gross at the well responds most to sand supply (mu* 0.34) and sea level (0.24), with sigma near mu*: the parameters interact there. 40 members, 4 at a time, take about 6 min.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch --ensemble examples/50_delta_supply_ensemble/ensemble.toml
```

The members are written to `examples/50_delta_supply_ensemble/output/ensemble/` (`members.csv`, `sensitivity.csv`). `python examples/check_examples.py 50_delta_supply_ensemble` prints the measures to compare with the analog.
