# Migrating flexural foredeep in front of a thrust belt

**Setting.** A thrust belt 150 km wide with 2 degree flanks (2.6 km high) moves east over its foreland at 10 mm/a for 20 Ma ([[horizontal_motion]] west of a deformation front that advances 5 km each 0.5 Ma); its load bends an elastic plate of Te 25 km (D = 1e23 N m = 1e30 dyne cm, the intermediate rigidity of Flemings and Jordan 1989) on a strip 100 km wide with free (broken) north and south sides, so the plate bends as in a cross-section; the flexure is updated every 0.1 Ma. Creep with the lowest mountain transport coefficient of Flemings and Jordan (100 m2/a) wears the belt down and fills the basin; all of it is land (no sea, as in their non-marine model), and eroded and deposited rock have one density.

**Nearest analog.** Foreland basins migrating ahead of thrust belts: the diffusion and flexure model of Flemings and Jordan (1989, Figs 3-7, Table 3), in which the basin keeps its width and moves with the load at the thrust velocity.

**What to check.** check_examples.py sums the 2-D line-load solution (Turcotte and Schubert 2014, eqs 3.130-3.136) over the load of the run and draws foredeep.png. The plate follows it within 2.4 %: at 10 Ma the deflection is 370 m at the front (381 m), 573 m at most (585 m), with the zero 90 km and a forebulge of 30 m 135 km ahead of the front. The foredeep low stays 10-20 km ahead of the front and moves 170 km in 18 Ma, 9.4 mm/a against the thrust velocity of 10 mm/a; creep lowers the belt (its top from 2.6 km to 0.9 km above the datum), so the load spreads and the forebulge comes nearer the front, from 165 to 110 km. The fill the front overrides leaves the record (196 km2 of cross-section at the start, 160 km2 at the end; the lateral-motion row of the log). The basin is only a few hundred metres deep: Flemings and Jordan load the plate with the whole thickened crust of a wedge kept at 2 degrees by accretion and get basins 2.6-7 km deep and 80-200 km wide (their Table 3); here only the relief of the moving belt loads it.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/88_migrating_flexural_foredeep/run.toml
```

The result is written to `examples/88_migrating_flexural_foredeep/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 88_migrating_flexural_foredeep` prints the measures to compare with the analog.
