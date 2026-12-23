# Macrotidal estuary: tidal channels, sand bars and mud flats

**Setting.** A river brings sand and mud to the head of a funnel-shaped estuary with a 4 m tidal range; the tidal prism drains through the estuary, its currents scour the channels where they are faster than the critical velocity of the grains (sand 0.35 m/s, mud 0.2 m/s) and the load settles where the water is quiet.

**Nearest analog.** Severn estuary and Bristol Channel (UK); Cobequid Bay - Salmon River estuary, Bay of Fundy (Canada).

**What to check.** Peak tidal currents (TIDE_VELOCITY_MAP) reach 2.5 m/s in the first step and settle at 1.2-1.5 m/s as the channels deepen to fit the prism; they stay near 0.2 m/s on the flats. Two channels, 300-400 m wide, cut along the estuary and deepen seaward (thalweg 4 m at x = 6 km, 8 m at 8 km, 11-12 m at the mouth, 1-6 m below the start) around a sand bar up to 5 m thick at x = 9-12 km. The rest of the estuary fills with mud flats, 1.7 m on average, and the intertidal area grows from 17 % to 47 % of the estuary. The channels keep 76 % sand, the flats 23 %. Without [tide] the river sand spreads over the estuary floor (59 % sand), there are no channels deeper than 3 m and the intertidal area stays below 20 %.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/42_macrotidal_estuary/run.toml
```

The result is written to `examples/42_macrotidal_estuary/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 42_macrotidal_estuary` prints the measures to compare with the analog.
