# Delta supply ensemble: what moves the shoreline

**Setting.** A river delta on a subsiding shelf (the base run) run 40 times by an ensemble file (Morris method, 8 trajectories): sand supply, subsidence rate, sea level at the end and dispersion vary; measures: shoreline position, delta volume, sand fraction, net-to-gross at a well on the delta front and offshore mud.

**Nearest analog.** Supply versus accommodation in shelf deltas (the shoreline-trajectory controls of the Holocene Rhone and Ebro deltas); sensitivity studies of forward models.

**What to check.** members.csv holds the four values and five measures of each member, sensitivity.csv the Morris mu* (mean of the absolute elementary effects, in measure units per whole range), mu and sigma. Sea level controls the shoreline: mu* 5.8 km over the 40 m range (mu negative: a fall moves it out), from 0.8-1.4 km at +20 m to 4.4-10.7 km at -20 m, where the shelf is laid bare (forced regression); then dispersion (1.0 km, landward when stronger), subsidence (0.8 km) and sand supply (0.17 km). Sand supply controls the sand fraction (mu* 0.11: 0.20-0.24 at 0.2 m3/s, 0.32-0.33 at 1 m3/s; the others below 0.02); dispersion controls the delta volume (0.21 km3, more erosion of the upland) and the offshore mud (3.8 m). Net-to-gross at the well responds to all four (mu* 0.14-0.26) with sigma above mu*: the parameters interact there. 40 members, 4 at a time, take about 40 s.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch --ensemble examples/50_delta_supply_ensemble/ensemble.toml
```

The members are written to `examples/50_delta_supply_ensemble/output/ensemble/` (`members.csv`, `sensitivity.csv`). `python examples/check_examples.py 50_delta_supply_ensemble` prints the measures to compare with the analog.
