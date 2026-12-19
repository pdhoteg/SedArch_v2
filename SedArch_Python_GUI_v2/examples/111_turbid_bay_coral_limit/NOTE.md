# Turbid bay: corals limited by suspended sediment

**Setting.** The bay, rivers and suspended load of example 79 (Gratacos et al. 2009) for 20 ka in 1 ka steps at a constant sea level, with two light-driven factories of [carbonatePlatform] instead of its producers: a coral factory (the reef of Masiero et al. 2020) and a ramp factory (their interior 2). The coral factory makes less in turbid water: its production is scaled by a table of the suspended load of [paleoEnvironment] (ENV_SUSPENDED), 1 up to 10 mg/L, the level above which suspended sediment harms corals (Rogers 1990), falling to 0 at 100 mg/L (our choice); the ramp factory has no such limit. One variant without the table.

**Nearest analog.** reefs kept away from river plumes and confined to clear water (Rogers 1990; Woolfe and Larcombe 1999), as on the Garraf horst of the Langhian Valles-Penedes Basin (Gratacos et al. 2009).

**What to check.** The log lists the coral factory with its suspended_sediment response and ends with its lowest factor (0, at 100.5 mg/L). run_examples.py also runs the variant into output/no_water_quality. check_examples.py prints the coral and ramp made by the suspended load (mean over the run) and draws turbid.png. The plume runs from the mouths to the open south-west: median 37 mg/L, 35 % of the bay under 10 mg/L. With the table the coral factory makes 4.85 km3 against 9.67 km3 without it: 9.7 m in water under 10 mg/L (9.8 m without), 5.6 m at 10-30 mg/L, 2.7 m at 30-100 and 0.8 m above 100 (9.3-9.9 m without); the ramp takes the room left (19.91 against 15.79 km3). The horst in clear water keeps its corals, as on the Garraf horst. Our choices: the factor 0 at 100 mg/L and the two factories (rates of Masiero et al. 2020); nothing is tuned.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/111_turbid_bay_coral_limit/run.toml
```

The result is written to `examples/111_turbid_bay_coral_limit/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 111_turbid_bay_coral_limit` prints the measures to compare with the analog.
