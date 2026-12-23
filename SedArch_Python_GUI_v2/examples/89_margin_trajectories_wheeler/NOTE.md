# Margin trajectories and Wheeler diagram

**Setting.** A strip of a source-to-sink margin (Ding et al. 2019) along dip: rivers erode mountains 1 km high and build deltas on a shelf 250 m deep, which subsides basinward, through three sea-level cycles of 10 Myr (0 to -50 m), with the river, deposition and creep settings of Ding et al.; [sequence] measures a dip section and three points every 0.1 Myr: the shoreline and the shelf edge and their trajectory classes, the accommodation and the sediment (dA, dS) and the stacking class from dA - dS, the deposit along the section, and the water depth and the sediment of every step along it (the Wheeler diagram).

**Nearest analog.** The quantitative stratigraphic analysis of Ding et al. (2019, Geosci. Model Dev. 12, 2571-2585) of a margin built through three sea-level cycles: shoreline and shelf-edge trajectory classes, accommodation succession, Wheeler diagram and sediment flux per unit width.

**What to check.** check_examples.py reads sections.csv, points.csv and wheeler.csv, takes the classes over windows of 0.5 Myr as Ding et al. do, compares them with their automatic classes (their Fig. 7) and draws wheeler.png (the Wheeler diagram of the section with the shoreline and the shelf edge, the trajectories against sea level, and dA - dS at the shoreline per window). The shoreline classes are DRTC 0-3, DTTC 3-5, TTC 5-10, DRTC 10-13, DTTC 13-15, TTC 15-19.5, DRTC 20-23, DTTC 23-25 and TTC 25-30 Myr, as Ding et al. in 55 of 60 windows (theirs: DRTC 0-4, 10-13.5, 20-23; DTTC 4-5, 13.5-15, 23-25; TTC 5-10, 15-20, 25-30). The shelf edge at the critical angle of 0.025 degrees agrees in 31 of 60: on this shelf the angle also picks the fronts of the deltas (in the ding2019_margin case 0.25 degrees with smoothing 2 keeps to the shelf break, which progrades from 238 to 253 km). dA - dS at the shoreline gives R (retrogradation) 3-10, 13-20 and 23-29.5 Myr and PA or APD in the falls, and the systems tracts put sequence boundaries (SB with MRS) at 3.4, 13.6 and 23.6 Myr (Ding et al.: 4.0, 13.5, 23.5). At the three wells dA adds up to the subsidence (210, 330, 420 m); the wells at 180 and 200 km fill to sea level (dS 249 and 377 m), the one at 220 km deepens from 76 to 85 m. The deposit along the section is mostly 1.8-2.6 km2/Myr in the first 10 Myr and falls to 1.0-1.3 km2/Myr by 30 Myr as the mountains wear down (Ding et al.: 0.7 rising to 2.0, then 1.5-2.8 km2/Myr). Unlike their margin, the plain of this strip is cut down to sea level and becomes a flat 100 km wide within 1 m of it, so the highstand shoreline floods far inland (to 81 km at 30 Myr).

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/89_margin_trajectories_wheeler/run.toml
```

The result is written to `examples/89_margin_trajectories_wheeler/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 89_margin_trajectories_wheeler` prints the measures to compare with the analog.
