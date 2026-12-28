# Scree apron: coalescing alluvial fans at a range front

**Setting.** Ephemeral floods from three canyons, no sea.

**Nearest analog.** Three neighbouring fans south of Badwater on the Black Mountains front, Death Valley, California (Jayko 2005, Earth-Science Reviews 73, 271-289, doi:10.1016/j.earscirev.2005.04.009, Table 3: S Badwater 2, 4 and 3).

**What to check.** Numbers of the run as given, at 100 ka; the first number of each three is the fan at y = 2.5 km, then 5.2 and 7.8 km. Distances are from the source, slopes and radii means and medians over directions within 30 degrees of straight out from the front.

- Radius of the deposit of 1 m and more: 2.25, 2.2 and 1.95 km.
- Slope in the first km 4.5, 4.9 and 2.3 % (2.6, 2.8 and 1.3 degrees), in the second 2.0, 2.2 and 1.0 %, in the third 0.6, 0.7 and 0.6 %: concave, falling away from the apex.
- Grain sizes 50, 1 and 0.05 mm: 69, 14 and 17 % of the deposit within 0.5 km of the sources, 9, 60 and 32 % beyond 2 km.
- Thickness 60, 64 and 25 m at the sources, 18, 20 and 6 m 1 km out, 1.5 to 3 m 2 km out.
- The fans merge: a deposit of 1 m and more joins the first and second since 38 ka and the second and third since 42 ka. At the end it is nowhere thinner than 11 m between the first two sources, 0.4 km out from the front, and than 7 m between the others, 0.7 km out.

**Measured inputs.** Supply: the volumes of the three fans, 18477439, 22303292 and 6447842 m3, over the 24 ka since which they grew (Jayko 2005, Table 3). Water: the 1-in-50-year flood of their watersheds of 5.2, 6.1 and 3.9 km2, Q = 760 A^0.506 (cfs, square miles; Gotvald et al. 2012, as given in doi:10.3133/sir20205082, eq. 2): 30.7, 33.2 and 26.4 m3/s. Size 50 mm: median of the late Pleistocene fan surfaces of northern Death Valley, 50 +- 5 mm, grains above 5 mm only (Brooke et al. 2018, doi:10.1029/2018JF004622).

**Against nature.** The measured fans hold what came down in some 24 ka; the run goes on at that rate for 100 ka and holds about four times as much. At 24 ka its fans are 1.4, 1.3 and 0.9 km in radius, 40, 42 and 16 m thick at the sources, 3.9, 4.2 and 2.0 % steep in the first km, and not yet merged. Small fans of Death Valley are much steeper: the means in the table of Volker et al. (2007, doi:10.1016/j.geomorph.2006.10.008) are 5.7 and 15 degrees (10 and 27 %), 2 to 12 times the first km here. The run shows the form, the fining and the merging, not the slope. The source is a fixed point, so each cone also builds back towards the mountain and leaves ground 4 to 15 m lower than the source behind it, which a real canyon mouth does not have.

**Assumed.** One 1-in-50-year flood of 5 h every 50 a (5 h is the length of the rain of one storm elsewhere in Death Valley), the sizes 1 and 0.05 mm, the shares 0.4, 0.4 and 0.2 of the supply, the grains of the older ground, and the same supply for 100 ka. The volumes are upper limits. The supply in flood is some 660 to 2000 times what the river law gives for the river it would shape itself (the log says so), and its mean grain, 25.5 mm, lies just outside the rivers measured for that law.

**Other floods.** The same supply with the 1-in-25-year flood (403 A^0.506: 16.3, 17.6 and 14 m3/s, flood_share 2.28e-5) and the 1-in-100-year flood (1350 A^0.506: 54.5, 59.1 and 46.9 m3/s, 5.7e-6), 5 h each, changes little: slope in the first km 4.3, 4.7 and 2.3 % and 4.9, 5.4 and 2.5 %; thickness at the second source 63 and 69 m; radius within 0.2 km; grain shares near the sources and beyond 2 km within 4 points; all three merged since 40 and 42 ka.

Run (from `SedArch_Python_GUI_v2`):

```bash
python -m sedarch examples/01_scree_apron/run.toml
```

The result is written to `examples/01_scree_apron/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 01_scree_apron` prints the measures to compare with the analog.
