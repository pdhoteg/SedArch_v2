# River-fed carbonate bay: suspended clastics and reefs

**Setting.** Six rivers bring 13.9 m3/s of fresh water with clay, fine sand and medium to coarse sand into a bay open to the sea on the south-west; the steady potential flow, the dispersed and settling suspended load (settling and critical velocities of each grade) and the salinity are solved each ka ([paleoEnvironment.water], [[paleoEnvironment.inflow]], [paleoEnvironment.suspension]). A ramp community (growth to 55 m) and a reef community (to 30 m) grow where the suspended load does not kill them (suspended_harm of each grade), and the lime mud they make is carried and settles like a fourth grade. Inflows, settling and critical velocities, dispersivity, mixing and the producer parameters are those of the Langhian Valles-Penedes experiment of Gratacos et al. (2009, Table 1) for 20 ka in 1 ka steps at a constant sea level (rates per year x 1000; the harm of each grade read as per kg/m3, the unit of its concentrations); the layout follows its open-boundary and inflow nodes on 40 x 25 km, the depths are schematic.

**Nearest analog.** Early Langhian (middle Miocene) Valles-Penedes Basin, Catalan Coastal Ranges (Gratacos et al. 2009; Permanyer 1990): fan deltas prograding from the faulted margin into a bay whose carbonate ramp and reefs grow on the Garraf horst, away from the clastic input.

**What to check.** The flow runs from the six mouths to the open south-west (fastest 64 m/day at a mouth, median 1.6 m/day in the first step); the river water brings the salinity below 1 over 89 % of the bay. Of the supply 85 % of the clay, 99.4 % of the fine sand and 99.95 % of the coarser sand settle in the bay; the rest leaves over the open edges, and 94 % of the lime mud settles. The suspended load falls from 0.41 kg/m3 within 2.5 km of a mouth to 0.02 kg/m3 beyond 20 km, and the carbonate share of the deposit rises from 14 % to 86 %: clastic tongues off the mouths, a carbonate ramp elsewhere (fields.png). The horst far from the mouths fills to sea level with carbonate only (8.0 m, 82 % reef), as on the Garraf horst; near the mouths the shallow water favours the reef community, but its deposit is mostly clastic. 64 % of the bay is within 1 m of sea level after 20 ka. Volumes (km3): clay 2.30, fine sand 1.57, coarser sand 1.27, ramp 7.72, reef 2.62, lime mud 4.48

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/79_river_fed_carbonate_bay/run.toml
```

The result is written to `examples/79_river_fed_carbonate_bay/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 79_river_fed_carbonate_bay` prints the measures to compare with the analog.
