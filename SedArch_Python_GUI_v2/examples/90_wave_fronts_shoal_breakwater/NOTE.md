# Wave fronts over a shoal and through a breakwater gap

**Setting.** A storm of 24 hours brings a swell from the west (2 m, 8 s) over a ramp 20 m deep to a sandy shore 8 km away, in 4 steps of 6 hours; [wave_fronts] finds the first arrival of the fronts by fast marching, carries the energy along their normals with shoaling, refraction, bottom friction (Swart 1974) and the breaking of irregular waves (Battjes and Janssen 1978), and lets it spread behind a gap; a submerged shoal (top 6 m deep) focuses the waves behind it and a breakwater with a gap 150 m wide shelters the shore behind it; the waves move the sand at the full calculated rate (sed_factor 1). The breakwater is loose sand like the rest of the bed, so it wears.

**Nearest analog.** The flow experiments of Tetzlaff (2005, J. Coastal Res. 21, 610-617, Fig. 3): waves over an incline with a hump that concentrates their energy by refraction, and through a slit in a barrier, whose fronts spread as circles behind it (diffraction).

**What to check.** check_examples.py reads WAVE_HEIGHT and WAVE_ERG_MAP and draws wavefronts.png. The swell of 2 m and 8 s brings 31.4 kW per m of crest; all of the 252.8 MW that enter the grid are lost in it. On the open coast the height follows linear shoaling at first and falls below it where the highest waves begin to break: 1.82 m at 15 m depth (1.83), 1.81 m at 10 m (1.87), 1.42 m at 5 m (2.05), 0.93 m at 3 m (2.25). The most energy is lost at 5 m depth, although fewer than 1 % of the waves break at any one place deeper than 1.6 m. The shoal focuses the fronts into a narrow band behind it: 37 kW/m are lost between 4 and 7 km east within 0.5 km of its axis, against 24 kW/m on the open coast and 15 kW/m 1-1.5 km to either side, and the height reaches 3.0 m 4.2 km east, in 8.8 m of water. Behind the breakwater the waves are mostly 0.3 m high (median 0.32 m) against 1.81 m in front of it, and the shore gets 1.0 kW/m against 3.8. The energy that passes the 150 m gap spreads as wavelets: 1.65 m 500 m behind it on its axis, 0.43 m at 30 and 0.38 m at 60 degrees off it. The floor is the same north and south of the gap but for the foot of the shoal, and so are the waves: the heights on the two sides agree within 0.02 m. In 24 hours the bed changes by -0.50 to +0.29 m, most at the breakwater, which loses 0.21 to 0.24 m along its walls and 0.50 m at its ends; 89,000 m3 of sand move. Where fronts meet, on the axis of the shoal and behind the middle of each wall, the energy runs on along a line one cell wide: the height there (up to 3.0 and 1.5 m) depends on the cell size and is not a prediction.

Run (from `SedArch_Python_GUI_v2`):

```bash
python -m sedarch examples/90_wave_fronts_shoal_breakwater/run.toml
```

The result is written to `examples/90_wave_fronts_shoal_breakwater/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 90_wave_fronts_shoal_breakwater` prints the measures to compare with the analog.
