# Deflation plain and lake: wind-blown sand and loess

**Setting.** A unimodal west wind of 15 m/s at 10 m blowing 7 % of the time (drift potential 1021 vector units, as the Peruvian barchan field, 1034; Kok et al. 2012, Fig. 3.4) moves the loose sand of an alluvial plain for 10 ka in 0.5 ka steps ([[paleoEnvironment.wind]], [paleoEnvironment.aeolian]). Each cell carries the saturated sand flux of Kawamura (1951, C = 2.78) with the fluid threshold of Shao and Lu (2000) for each grain size; the plain deflates down to the lake level, the granules the wind cannot lift stay behind, and the sand blown into the lake is laid there. Saltation lifts the coarse silt (sandblasting efficiency 1e-4 1/m, within 1e-5 to 1e-2 1/m; Kok et al. 2012, eq. 4.14), which settles downwind over L = U 2 eps/w^2 (Tsoar and Pye 1987, eps = 1 m2/s).

**Nearest analog.** Deflation of alluvial and outwash plains by strong unimodal winds, sand blown into a lake basin, and proximal loess downwind (Pye 1995; Tsoar and Pye 1987); wind regime of the Peruvian coastal barchan fields (Kok et al. 2012).

**What to check.** The log ends with the aeolian totals: 8.82 km3 of sand lifted, 7.04 km3 laid and 1.78 km3 blown off the east edge; 1.72 km3 of dust lifted, 1.08 km3 laid as loess and 0.65 km3 carried off. check_examples.py prints the sand flux, the deflation and its lag, the lake fill and the loess, and draws aeolian.png (a section along the middle row, the loess and the sand flux). The west plain carries 39.0 m3/m/a of sand (median, first step): a barchan 50 m wide would move 50 Q/W = 39 m/a (Duran et al. 2010), within the 30-100 m/a observed (Kok et al. 2012). The plain is lowered 2.99 m on average (of 3.36 m above the lake); 91 % of it is stripped to the lake level under a lag of the 1 mm granules the wind cannot lift (fluid threshold 0.52 m/s, u* 0.45 m/s), 0.1 of the stripped column (0.31 m). 4.54 km3 of sand fills 83 % of the lake (5.99 km3 of water) from its upwind shore; along the middle row the front moves 13.5 of 16 km. Loess settles beyond the sand front: 3.84 m at 44.2 km falling to 0.61 m at 55.8 km, an e-folding length of 6.4 km against L = 5.8 km for 0.03 mm silt; it accretes at 0.17 mm/a on average (0.38 mm/a at most), the order of loess (below 0.3 mm/a over long times, Pye 1995)

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/80_deflation_plain_lake/run.toml
```

The result is written to `examples/80_deflation_plain_lake/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 80_deflation_plain_lake` prints the measures to compare with the analog.
