# Fuzzy-rule carbonate platform: reef, lagoon and muddy shore

**Setting.** Carbonate grows by four fuzzy rules of the kind of Nordlund (1999): if the water is photic and exposed to the waves and clear then the growth is fast (reef, 1 m/ka), if photic, sheltered and clear then moderate (0.5 m/ka), if dim and clear then slow (0.2 m/ka), and if muddy then none; the sets are water depth (light after Bosscher and Schlager 1992), the wave energy of [wave_fronts] and the clastic rate (turbidity, the clarity limits of the tropical factory); a ramp deepens east from a coast with a river that brings sand and mud, a bank rises to 6 m below sea level 9 km out, and a swell comes from the east.

**Nearest analog.** The fuzzy-logic model of carbonate sedimentation of Nordlund (1999, Computers & Geosciences 25, 449-456), whose rules make a reef where the water is photic, warm, exposed and far from a river, and the production rates of tropical carbonate factories (Schlager 2003).

**What to check.** check_examples.py reads WAVE_ERG_MAP and TURBIDITY_MAP, works out the rule rate for the fields of the first step and draws fuzzy.png. Where the river plume never reaches, the carbonate of the first step is the rule rate times 1 ka (3118 of 3161 nodes within 1 mm, all within 0.02 m: the wave map compared is the one at the end of the step). Over the run the clear sheltered shelf at 12-20 m grows 0.51 m/ka (rule: moderate, 0.5), the dim shelf at 40-60 m 0.20 m/ka (slow, 0.2), and the exposed photic nodes 0.96 m/ka in the first step (fast, 1); where the plume brings 0.1 m/ka of mud or more the rate falls to 0.35 m/ka on average, and the bank, 6 m deep at the start, grows up to sea level (0.1-1.0 m below it at the end, after 6.5 m of carbonate).

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/91_fuzzy_carbonate_platform/run.toml
```

The result is written to `examples/91_fuzzy_carbonate_platform/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 91_fuzzy_carbonate_platform` prints the measures to compare with the analog.
