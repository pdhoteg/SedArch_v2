# Glacial lake outburst flood: valley cut and fan delta

**Setting.** A glacial lake outburst flood ([[highEnergyEvents.flood]], 5340 m3/s for 2 hours) runs down a valley of slope 0.015 into a lake; it cuts the valley floor and builds a fan delta at the mouth, gravel near the mouth and finer grains further out; Manning depth and speed in a 66 m wide channel (n 0.05), sediment capacity from the Engelund and Hansen (1967) total load.

**Nearest analog.** the 2023 South Lhonak outburst flood, Sikkim (Sattar et al. 2025, Science 387, eads2659, doi:10.1126/science.ads2659): 5340 m3/s, 9 m deep and 9 m/s at Chungthang, Manning n 0.05; 308 to 856 m3 of erosion per metre of valley in the first 30 km below the lake, where no landslides were triggered (table S3).

**What to check.** The log gives the transport factor from the Engelund and Hansen (1967) total load of the bed median (1 mm) at 5340 m3/s in the 66 m channel on the mean slope from the entry, 29.65, and ends with the flood totals: the flood eroded 672800 m3, brought 717000 m3 into the lake and carried 193200 m3 of the fine load out over the grid edge (the volumes brought and carried count again sediment that is laid and taken up again on the way). Along the valley, down to 1.68 km, HEE_FLOW_DEPTH and HEE_SPEED, the peak flow on the valley before it is cut, are 9.0 m and 9.0 m/s (Sattar et al. 2025: 9 m and 9 m/s at Chungthang for 5340 m3/s). In 2 hours at that discharge the flood cuts 27.3 m at its entry, 19.8 m at 0.6 km, 8.6 m at 1.35 km and 1.2 m at 1.85 km, nearly levelling the valley floor; the erosion is 362 m3 per metre of valley (89 to 681), against 308 to 856 m3 per metre measured in the first 30 km below the lake, where no landslides were triggered (Sattar et al. 2025, table S3; there the discharge was up to 48500 m3/s, so this is an order-of-magnitude check, made by validation/high_energy_benchmarks.py). With the calibrated transport_factor 0.1 used before, the flood eroded only 10 m3 per metre. At the mouth the flood builds a gravel fan delta, 0.85 m thick at 2.0 km (58 % 64 mm, 31 % 8 mm and 10 % 1 mm), 1.5 m at 2.1 km (80 % 64 mm), 2.1 m at 2.2 km (all 64 mm) and 3.6 m at its front at 2.35 km (71 % 8 mm and 29 % 1 mm), with sand (1 mm, 82 %) beyond it, 0.4 m at 2.4 km thinning to 0.07 m at 2.7 km: a fan delta fining outward from 2.2 km.

Run (from `SedArch_Python_GUI_v2`):

```bash
python -m sedarch examples/63_outburst_flood_fan/run.toml
```

The result is written to `examples/63_outburst_flood_fan/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 63_outburst_flood_fan` prints the measures to compare with the analog.
