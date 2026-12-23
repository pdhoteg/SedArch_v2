# Paleobathymetry example: a synthetic passive margin

A margin rifted at 120 Ma, with beta rising seaward to about 2.6, is filled by five intervals of sand and shale that prograde seaward. It was built forward by `tools/make_example.py` with Airy isostasy, compaction and McKenzie subsidence. A 0–60 m regional tilt since 23 Ma was added that the backstrip is not told about, as real basins have.

| Path | Content |
|---|---|
| `margin.toml` | the setup: six horizons, McKenzie subsidence with beta found from the data, four wells with PWD on the miocene and oligocene, a facies map on the pliocene, Monte Carlo uncertainty |
| `maps/` | present-day horizon depths, sand fractions, the facies map |
| `truth/` | the true paleo water depths and beta, to compare with |
| `margin_out/` | the result, with `report.html` |

```bash
python -m paleobathy examples/margin/margin.toml
python -m paleobathy examples/margin/margin.toml --app
```

Try it in the app:

* Look at "Backstrip only" against "Paleo water depth" on the miocene horizon: the wells correct the hidden tilt.
* Switch isostasy to flexural and watch the shelf edge rise above sea level.
* Press Play to step the decompacted section from the pre-rift to today.

See the [user guide](../../README.md) and [docs/METHOD.md](../../docs/METHOD.md).
