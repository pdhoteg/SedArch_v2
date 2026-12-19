# Tsunami sand sheets on a beach and coastal plain

**Setting.** Three tsunami waves ([highEnergyEvents], one each at 0.5, 1.5 and 2.5 ka, so that each lays its own layer) each take 0.012 m of sand from the shoreface down to 30 m and spread it over a coastal plain sloping 1:120 with a water surface 4.85 m above sea level from the shore to the run-up limit 580 m inland, Froude 0.9; every grain class settles along the way at its own rate.

**Nearest analog.** the 2004 Indian Ocean tsunami deposit at Ranganathapuram, Tamil Nadu (Bahlburg and Weiss 2007; Tang and Weiss 2015; Tang et al. 2016): sheets 0.21 to 0.09 m thick at 120 to 207 m inland (up to 0.3 m), moderately to well sorted coarse and medium sand with no landward fining, often three layers, run-up 580 m and 4.85 m high, flow at least 3.5 m deep, sand from water less than about 30 m deep.

**What to check.** The log ends with the high-energy totals: 3 events took 12960 m3 from the shoreface (0.012 m each from the sea floor shallower than 30 m) and laid all of it on land (the sheets keep the mass exactly). The flow is 4.8 m deep at the shore, 3.8 m at 120 m and 3.1 m at 207 m inland (Bahlburg and Weiss 2007: at least 3.5 m), with speeds 6.2, 5.5 and 5.0 m/s (published inversions 5.0 to 3.3 m/s, 2.9 to 2.5 m deep), and reaches 575 m inland. Each sheet (one layer per event, HEE_DEPOSIT) is 0.09 m thick at the shore and thins to 0.05 m at 207 m and 0.01 m at 400 m inland; it ends 555 m inland. The three together are 0.21, 0.17, 0.16 and 0.14 m thick at 120, 160, 177 and 207 m inland, against 0.21, 0.12, 0.10 and 0.09 m measured at Ranganathapuram: the source thickness is set so that the first value matches, and the model sheet then thins landward more slowly than the measured one. Between 120 and 207 m the mean grain size hardly changes (0.46 to 0.42 mm; coarse and medium sand 58 to 53 %), as at Ranganathapuram, where the sheet does not fine landward; further inland, where the flow is shallower and slower, the model sheet fines (0.30 mm at 400 m). inverse.toml runs the inverse calculations with published inputs (python -m sedarch.highEnergyEvents examples/62_tsunami_sand_sheet/inverse.toml): rolling speeds 11.87 and 6.07 m/s and joint-bounded lifting 9.04 m/s for Cairns 1 and Exmouth 1 (Nandasena et al. 2011: 11.9, 6.1 and 9.0), 8.96 m/s for the Jaffe and Gelfenbaum (2007) base sheet 5 m deep (9.1) and 1.93-2.19 m/s, 2.42-2.75 m deep for Moore et al. (2007).

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/62_tsunami_sand_sheet/run.toml
```

The result is written to `examples/62_tsunami_sand_sheet/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 62_tsunami_sand_sheet` prints the measures to compare with the analog.
