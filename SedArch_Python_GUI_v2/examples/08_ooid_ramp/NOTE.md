# Ooid ramp: carbonate ramp without a rim

**Setting.** Open coast swept by the waves of the north-western wind, over the last 7.1 thousand years: ooids grow in less than 3 m of water, skeletal sand down to the end of the grid; the waves carry both down the slope; sea level rises 1 m above today's and falls back.

**Nearest analog.** Ooid sands of western Sabkha Matti near Sila, Abu Dhabi, Persian Gulf (Loreau and Purser 1973, pp. 288-290, figs. 8 and 9).

**What to check.** A gentle ramp without a rim, with a shoal of ooid sand along the shore. At the end the water is 2, 5 and 10 m deep at 0.9, 1.25 and 6.0 km from the shore (map: 0.7, 1.25 and 2.9 km). Ooids make up 94 % of the top 10 cm in less than 1 m of water, 89 % at 1-2 m, 80 % at 2-5 m and 5 % at 5-10 m (nature: nearly pure on a flat 0.5 km wide down to about 2 m, then rapidly skeletal sand; 10-90 % at 2-5 m on the tidal delta near Abu Dhabi). The deposit is at most 4.8 m thick (mean along the coast) and thinner than 2 m in 90 % of the sea (nature: up to about 10 m, large areas less than 2 m; Kassler 1973). Steepest slope 0.5 degrees (mean along the coast; 1.3 between two cells).

**What is put in and what comes out.** Put in: the sea floor at the start is today's, so the agreement of the 2 and 5 m contours proves little; the depths where ooids grow are given. The thickness follows from the ASSUMED growth rates: with ooids at half and at twice the rate it is 4.0 and 5.9 m. Results: the ooids stay in a belt along the shore, the ooid share falls with depth, and the front of the shoal steepens from 0.3 to 0.5 degrees but builds no rim. The shore ends 1.0 km farther out; this comes from the fall of sea level: with today's sea level throughout it does not move, and without growth it goes back 0.3 km.

**Limits.** The 10 m contour ends at twice its distance on the map: the floor there is nearly flat, and 1.4 m of skeletal sand moves the contour far. At 2-5 m there are more ooids than the rapid change at Sila suggests. The front of the shoal becomes uneven along the coast (its 3 m contour by 0.5 km), from the small relief of the start and waves that come exactly square to the coast; with waves at 45 degrees it stays straight. No tide, no currents along the coast, no wind-blown sand, no mud. The well-known ooid shoals of eastern Abu Dhabi are not used: they lie on tidal deltas, which need tides and inlets.

**Measured inputs.** Distances of the 2, 5 and 10 m contours: read from fig. 9 of Loreau and Purser (1973). Slope farther out 35 cm/km (Purser and Seibold 1973, p. 3). Ooids 0.35 mm (0.3-0.4 mm on the flat, Loreau and Purser). Skeletal sand 0.5 mm: the limit between the medium and the coarse shell sands of Wagner and van der Togt (1973, types 1 and 2). Ooids in less than 3 m of water (Wagner and van der Togt, p. 140). Sea level: 0.2 m above today's 7.1-6.9 thousand years ago, at least 1 m after 5.3-4.6, today's by 1.4-1.2 (Lokier et al. 2015). Waves: heights and their share of the time in the north-western sector, measured in 6 m of water off Saadiyat (Hamza et al. 2018, table 4), one group for each class.

**ASSUMED.** Growth 1.0 m/ka for ooids and 0.2 m/ka for skeletal sand (no source gives a rate; not fitted). The sea floor of 7.1 thousand years ago is today's. Land rising 1.5 m in 1 km; relief of 0.1 m. Sea level straight between the dates, 1 m from 5.3 to 4.0 thousand years ago (1 m is a minimum). Ooids grow fully from 0.5 to 2 m of water; skeletal sand fully from 2 m to 20 m, the wave base (Purser and Seibold 1973), and none below 36 m. The waves of Saadiyat, some 270 km to the east, hold at Sila and in deep water; they come square to the coast; the highest waves have the longest periods; waves from other directions are left out.

**Sources.** Purser, B.H. (ed.) 1973, The Persian Gulf, Springer, doi:10.1007/978-3-642-65545-6 (chapters by Kassler, by Loreau and Purser, by Purser and Seibold, and by Wagner and van der Togt). Lokier et al. 2015, Quaternary Research, doi:10.1016/j.yqres.2015.04.007. Hamza et al. 2018, Water 10, 985, doi:10.3390/w10080985.

Run (from `SedArch_Python_GUI_v2`):

```bash
python -m sedarch examples/08_ooid_ramp/run.toml
```

The result is written to `examples/08_ooid_ramp/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 08_ooid_ramp` prints the measures to compare with the analog.
