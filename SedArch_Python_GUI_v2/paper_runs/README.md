# Runs behind the paper on carbonate slopes

Inputs and scores of the SedArch v2 runs in: Dhote, P., "Can present
knowledge predict how carbonate slopes grow? A forward-model test on the western
margin of the Great Bahama Bank".

| Folder | Runs |
|---|---|
| `great_bahama_bank/` | the 60-case grid with 10 ka steps, nine cases again with 5 ka steps, one with 2.5 ka steps |
| `luconia_wide_mounds/` | five Central Luconia runs from wider starting mounds, 200 m cells and 2.5 ka steps |

Each folder holds:

- `cases/<case>/run.toml`: the run file
- `maps/`: start surfaces
- `results/<case>.zip`: the full result (`<case>.gridb` inside, 110-480 MB unpacked);
  about 420 MB in all, so not kept in the GitHub repository
- `scores.csv`: every measure of every case
- `score.py`: makes `scores.csv` from the results

## Run and score a case

From the `SedArch_Python_GUI_v2` folder:

```bash
python -m sedarch paper_runs/great_bahama_bank/cases/s60_m3_flat_H2/run.toml
python paper_runs/great_bahama_bank/score.py s60_m3_flat_H2
```

A 10 ka case takes roughly 10 minutes to an hour or more on a desktop computer.
`score.py` without a case name scores all results in `results/` and writes
`scores.csv`; it needs the zip files.

## Great Bahama Bank cases

`s60_m3_flat_H2` means subsidence 60 m/My, margin factory 3 m/ka, flat floor and
flows 2 m thick. `rising` is the rising floor, `H6.67` the 6.7 m flows, and `5ka_`
or `2.5ka_` a shorter time step. Subsidence, margin growth rate, floor shape, flow
thickness and bank-top stress are assumed; the run files mark assumed inputs and
give the sources of the others. `make_cases.py` writes all run files and start
surfaces.

In `scores.csv`, `bank` is `drowned` where more than 30 m of water covers the bank
at the end; such a case has no edge and no score. The seven measures follow Table 2
of the paper. `water_depth_1005_m` and the like are the final water depths at the
drill sites' distances from the edge, measured from the model's own edge.

Sea level: 5 ka means of Miller et al. (2020), data at NOAA, https://doi.org/10.25921/bz1y-5z47.

## Central Luconia cases

Example 109 (`examples/109_luconia_fitted_drowning`) with another starting mound:
-55 + 50 exp(-(r/R)^4) metres. `7`, `8` and `10` are the mound widths in km, `5x10`
is an elongated mound, and `9_p300` is 9 km wide with a subsidence pulse of 300 m/My
in place of 200. Sources are in the run files and in the note of example 109.
