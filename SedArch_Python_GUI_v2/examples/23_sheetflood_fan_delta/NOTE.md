# Sheetflood fan delta: unconfined floods building a fan into the sea

**Setting.** A steep range in the west with a 3 km wide catchment, a gravelly piedmont and a narrow coastal plain, then a steep coast into deep water; rain over the catchment runs off as sheet flow (30 m3/s on average), eroding the range and spreading over the piedmont to the sea, where its load settles: coarse grains next to the coast, mud in a plume.

**Nearest analog.** Dahab and Nuweiba fan deltas, Gulf of Aqaba.

**What to check.** The catchment lowered by sheet flow (about 60 m in 100 ka); a gravel fan up to about 25 m thick spreading from the range front, sandier down the fan; at the coast a sandy fan delta building about 0.4 km out into the sea opposite the catchment, while the coast on either side, without supply, retreats a little; mud carried offshore in the plume, about 2 m thick next to the delta and a few cm thick 6 km out. The flow is spread thin over the fan (a few cm deep for the long-term mean discharge, listed as SFLOW_DEPTH_MAP).

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/23_sheetflood_fan_delta/run.toml
```

The result is written to `examples/23_sheetflood_fan_delta/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 23_sheetflood_fan_delta` prints the measures to compare with the analog.
