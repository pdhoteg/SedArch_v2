# Glacial lake outburst flood: valley cut and fan delta

**Setting.** A glacial lake outburst flood ([[highEnergyEvents.flood]], 5340 m3/s for 2 hours) runs down a valley of slope 0.015 into a lake; it cuts the valley floor and builds a fan delta at the mouth, gravel near the mouth and finer grains further out; Manning depth and speed in a 66 m wide channel (n 0.05).

**Nearest analog.** the 2023 South Lhonak outburst flood, Sikkim (Sattar et al. 2025): 5340 m3/s, 9 m deep and 9 m/s at Chungthang, Manning n 0.05.

**What to check.** The log ends with the flood totals: the flood eroded 18400 m3, brought 16100 m3 into the lake and carried 4800 m3 of the fine load out over the grid edge. Along the 2 km valley HEE_FLOW_DEPTH and HEE_SPEED are 9.0 m and 9.0 m/s (Sattar et al. 2025: 9 m and 9 m/s at Chungthang for 5340 m3/s); they fall to 2.7 m/s where the valley meets the lake. The flood cuts up to 3.6 m at its entry, where it picks up its load, and little further down the valley, already loaded; at the mouth (x 1.95-2.05 km) it lays 0.4 m of gravel (64 mm), then 0.14 m of finer gravel and sand at 2.1 km, 0.05 m at 2.2 km and a thin sand (1 mm) further out: a fan delta fining away from the mouth.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/63_outburst_flood_fan/run.toml
```

The result is written to `examples/63_outburst_flood_fan/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 63_outburst_flood_fan` prints the measures to compare with the analog.
