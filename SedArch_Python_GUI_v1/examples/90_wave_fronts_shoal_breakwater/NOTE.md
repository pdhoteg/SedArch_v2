# Wave fronts over a shoal and through a breakwater gap

**Setting.** A swell from the west (2 m, 8 s) runs over a ramp 20 m deep to a sandy shore 8 km away; [wave_fronts] finds the first arrival of the fronts by fast marching, carries the energy along their normals with shoaling, refraction, bottom friction (Swart 1974) and breaking (Miche 1944), and lets it spread behind a gap; a submerged shoal (top 6 m deep) focuses the waves on the shore behind it and a breakwater with a gap 150 m wide shelters the shore behind it; the wave dispersion moves the sand with the energy the waves lose.

**Nearest analog.** The flow experiments of Tetzlaff (2005, J. Coastal Res. 21, 610-617, Fig. 3): waves over an incline with a hump that concentrates their energy by refraction, and through a slit in a barrier, whose fronts spread as circles behind it (diffraction).

**What to check.** check_examples.py reads WAVE_HEIGHT and WAVE_ERG_MAP and draws wavefronts.png. The swell of 2 m and 8 s brings 31.4 kW per m of crest; 251.6 of the 252.8 MW that enter the grid are lost in it (the rest leaves over the north and south edges). On the open coast the height follows linear shoaling to within 2 % down to 10 m and stays below it in shallower water, where bottom friction (Swart) takes energy: 1.82 m at 15 m depth (1.83), 1.84 m at 5 m (2.05); breaking (Miche) starts at 2.1 m depth with H/d 0.85, and 20 kW/m are lost on the shore. The shoal focuses the fronts into a band behind it: 48 kW/m are lost between 4 and 7 km east behind it, against 7 kW/m on the open coast and 4.6 kW/m 1-1.5 km to either side, and the height reaches 5.9 m (Miche-limited) 4.9 km east in 7.8 m of water; the shore behind it gets less (11 against 20 kW/m) because the focused waves break further out. Behind the breakwater the waves are mostly 0.3-0.4 m (median 0.37 m) against 1.85 m in front of it and the shore loses 2 kW/m; the energy that passes the 150 m gap spreads as wavelets: 1.75 m 500 m behind it on its axis, 0.46 and 0.36 m at 30 and 60 degrees off it.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/90_wave_fronts_shoal_breakwater/run.toml
```

The result is written to `examples/90_wave_fronts_shoal_breakwater/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 90_wave_fronts_shoal_breakwater` prints the measures to compare with the analog.
