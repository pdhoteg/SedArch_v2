# Tsunami sand sheet on a measured coastal profile (Kalpakkam)

**Setting.** Three tsunami waves ([highEnergyEvents], one each at 0.5, 1.5 and 2.5 ka) each take sand from the shoreface down to 30 m and spread it over the measured Kalpakkam profile (5 m cells) under a water surface falling from 5.5 m above sea level at the shore to 4.2 m at the run-up limit 420 m inland, Froude 0.9; every grain class settles along the way at its own rate.

**Nearest analog.** the 2004 Indian Ocean tsunami deposit on the Kalpakkam transect, Tamil Nadu (Srinivasalu et al. 2007): inundation 420 m, run-up 4.2 m, sheet up to 36 cm thick 50 m from the mean water line, thinning landward and ending near the inundation limit, mean grain size fining landward from 1.1 to 2.1 phi, two normally graded units from three waves.

**What to check.** The log ends with the high-energy totals: 3 events took 3240 m3 from the shoreface (0.012 m each, as in tsunami_sand_sheet) and laid all of it on land. The ground is the Kalpakkam transect of Srinivasalu et al. (2007, Fig. 3I), digitised every 10 m (KALPAKKAM_GROUND in make_examples.py); the shoreface (1:60), the source (to 30 m deep, 0.012 m per wave) and the grain mix are those of tsunami_sand_sheet, not measured here. The run-up distance (420 m) and height (4.2 m) are published; the water level at the shore was not measured on this transect and is fitted to the measured thickness: 5.0, 5.25, 5.5, 5.75 and 6.0 m give root-mean-square misfits of 4.2, 2.7, 1.9, 1.8 and 2.2 cm at 50, 100, 200, 300 and 400 m (the coast had water levels of 4 to 11 m). With 5.5 m the flow is 3.3 m deep and 5.1 m/s at the shore, 2.0 m and 4.0 m/s at 50 and 100 m, 2.7 m and 4.7 m/s in the low at 200 m, 1.2 m and 3.1 m/s at 400 m, and reaches 418 m. The three sheets together are 37.6, 23.8, 11.8, 5.7 and 1.9 cm thick at 50, 100, 200, 300 and 400 m against 36, 28, 12, 6 and 2 cm measured (Fig. 3J), and end at 418 m (measured about 430 m). The mean grain size fines landward from 1.2 phi (0.43 mm) near the shore to 1.8 phi (0.29 mm) at 200 m and 2.3 phi (0.20 mm) at 400 m, against 1.1 phi at 25 m, 1.4-1.5 phi at 40-50 m, 1.9 phi at 200 m and 2.1 phi at 440 m measured (read from Fig. 3K; the text of the paper gives 1.1-1.6 phi for this transect, so the values beyond 50 m are uncertain). The model differs near the shore: it lays 34-42 cm in the first 30 m, where the tsunami eroded the beach and berm and the measured sheet begins only about 25 m inland, so it holds 65 m3 of sand per metre of coast against about 54 m3 measured.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/66_kalpakkam_tsunami_sheet/run.toml
```

The result is written to `examples/66_kalpakkam_tsunami_sheet/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 66_kalpakkam_tsunami_sheet` prints the measures to compare with the analog.
