# Deltaic reservoir export: corner-point grid, horizon grids and layer table

**Setting.** Two rivers build a wave-influenced delta on a shelf through a 12 m fall and rise of sea level, with compaction, facies (channel and delta-front sands net) and the source of the deposit; after the run the final layers are exported as an Eclipse corner-point grid (model.grdecl: geometry, ACTNUM, PORO, grain fractions, facies, NTG, sources), the horizons as ZMAP+ and CPS-3 grids and as points, and the layers as a table.

**Nearest analog.** the forced-regressive and transgressive deltaic wedges of the Late Pleistocene Rhone and Ebro shelves, built into reservoir grids for flow simulation and geomodelling.

**What to check.** 0.354 km3 of deposit, up to 11 m, mostly the shelf reworked by the waves (82 %, the rivers 10 % and 8 %); the log gives the facies (shelf mud 55 %, prodelta 30 %, delta front 9 %, floodplain 4 %, channel sand 2 %) and the net, and lists the five exported files. model.grdecl is a corner-point grid of 160 x 100 x 12 cells (one per node and step, K = 1 the top): check_examples.py reads it back and finds the corner depths within 0.5 mm of the mean of the horizons around each corner, no corner with its base above its top, 68744 active cells (every layer of 1 cm or more) holding 0.3532 of the 0.3535 km3, the corner-point bulk volume 0.3535 km3, PORO within 5e-5 of the Athy law of [compaction] worked out again from the grain fractions and depths (0.40 to 0.70, pore volume 0.21 km3), FACIES and NETBODY as in the result in every active cell, NTG giving 0.035 km3 of net (net-to-gross 0.099) and PROV1-3 within 5e-5 of the PROV_ maps. The 13 horizons of model_zmap/ (ZMAP+), model_cps/ (CPS-3) and model.xyz, the top in model.zmap and model.cps, and the thickness and porosity of the 192000 rows of model.csv all match the result within 5e-5 m. reservoir.png shows the cells along the sandy river by porosity and by net, and the top horizon read from model.zmap. The numbers are those of double precision; with SEDARCH_PRECISION=32 they differ a little.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/57_deltaic_reservoir_export/run.toml
```

The result is written to `examples/57_deltaic_reservoir_export/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 57_deltaic_reservoir_export` prints the measures to compare with the analog.
