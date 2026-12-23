# SW Madagascar Last Interglacial fringing reef — advanced case

Reference: Boyden P., Stocchi P., Rovere A. (2023). Refining patterns of
melt with forward stratigraphic models of stable Pleistocene coastlines.
*Earth Surface Dynamics* 11, 917-931. doi:10.5194/esurf-11-917-2023

The paper models a fringing reef on a tectonically stable coast of SW
Madagascar from 400 ka to the present. It restarts three Last
Interglacial (LIG) sea-level scenarios from a common run at 150 ka and
asks which melt pattern is consistent with the fossil reef flat observed
at +2.1 m. This case rebuilds that experiment in SedArch with five
carbonate growth classes, two wave climates, subaerial weathering
(`[karst]`), a two-part run (`continue_from`), facies, systems tracts and
synthetic wells.

## What the paper reports

| scenario | LIG sea level | greatest LIG thickness | back-reef water depth (B) | LIG at the crest (C) |
|---|---|---|---|---|
| Baseline | peak 2.11 m at 126 ka | 24.5 m | 17 m | below present sea level |
| Full | 8.33 m by 125 ka, slow fall | 24.1 m | 22 m | above, top +3.5 m |
| G2A5 | 3.55 m 126-124 ka, rise to 6.43 m after 118 ka | 13.0 m | 18 m | below |

The observed reef flat is at +2.1 m.

## Set-up (`make_case.py`)

| item | value |
|---|---|
| grid | 50 m cells, 361 × 101 (18 × 5 km), as in the paper |
| time | part 1: 400-150 ka, 25 steps of 10 ka (`Baseline_400_150`); part 2: 150-0 ka, 150 steps of 1 ka, `continue_from` part 1 |
| initial surface | schematic profile: land to +30 m, coast at 3 km, reef crest at 4.5 km (-8 m), slope to -2000 m at 18 km; gentle relief along the coast |
| sea level | schematic of the paper's Fig. 3a outside the LIG; the three LIG scenarios from the paper |
| carbonates | corals 2.5, encrusting 1.5, tabular 2.0, sand 1.0, mud 1.0 m/ka with the depth curves of Fig. 2 |
| waves | mean waves 1.075 m amplitude, 8 s, 90 % of the time; storm waves 3.41 m, 12 s, 10 % |
| transport | dispersion 0.5 m²/ka on the slope; wave transport |
| weathering | `[karst]` 0.1 m/ka (the paper's 100 m/Myr) on all classes above sea level; the `_k40` runs use 0.04 m/ka in part 2 |
| outputs | facies (reef framework, reef sand, ...), systems tracts, synthetic wells B (3.9 km) and C (4.6 km) |

Weathering sensitivity: `Baseline_k40`, `Full_k40` and `G2A5_k40` repeat
part 2 with `[karst]` at 0.04 m/ka. The rate is chosen so that about 5 m
of the Full highstand flat (+8.5 m) would be removed in the roughly
115 kyr of exposure, leaving the paper's +3.5 m.

Simplifications, compared with the paper:

- The starting surface is schematic; the paper used its own profile.
- The sea level outside the LIG is schematic; the paper's GIA-corrected
  curves are not used (the model inputs on Zenodo were not used).
- Grain sizes are chosen here; the conversion of reef to sand and mud is
  not modelled.

## Running

```bash
python case_studies/madagascar_reef/run_case.py
```

Part 1 takes about 10 min, each part-2 run about 25-30 min (the six run
in parallel). `compare_case.py` prints the measures and writes
`<scenario>/output/comparison.png` and `comparison_all.png`.

## Results

Weathering 0.1 m/ka (the paper's rate):

| measure | paper B / F / G | Baseline | Full | G2A5 |
|---|---|---|---|---|
| greatest LIG thickness today (m) | 24.5 / 24.1 / 13.0 | 33.7 | 34.4 | 34.2 |
| greatest LIG thickness laid down (m) | — | 48.5 | 54.2 | 56.0 |
| where | reef | x = 7.3 km (slope apron) | 7.25 km | 7.25 km |
| LIG at well C: thickness / top today (m) | — / — / — | 2.0 / -9.3 | 8.3 / -3.0 | 6.9 / -4.3 |
| well C top above present sea level | no / yes (+3.5) / no | no | no | no |
| greatest LIG water depth at well B (m) | 17 / 22 / 18 | 2.1 | 3.6 | 2.8 |
| highest preserved LIG deposit (m) | observed +2.1 | -9.2 | -2.6 | -4.1 |

Weathering 0.04 m/ka (`_k40`):

| measure | paper B / F / G | Baseline_k40 | Full_k40 | G2A5_k40 |
|---|---|---|---|---|
| greatest LIG thickness today (m) | 24.5 / 24.1 / 13.0 | 37.3 | 39.4 | 39.3 |
| LIG at well C: thickness / top today (m) | — / +3.5 (Full) / — | 9.0 / -2.3 | 15.1 / +3.8 | 13.7 / +2.4 |
| well C top above present sea level | no / yes / no | no | **yes** | yes |
| greatest LIG water depth at well B (m) | 17 / 22 / 18 | 2.0 | 3.6 | 2.8 |
| highest preserved LIG deposit (m) | observed +2.1 | -2.2 | +4.1 | +2.5 |

Reef top at well C through time (m):

| age (ka) | 130 | 126 | 125 | 120 | 115 | 100 | 50 | 10 |
|---|---|---|---|---|---|---|---|---|
| Baseline (sea level) | -40 | 2.1 | 1.6 | -3.0 | -18.8 | -25 | -62.5 | -41.7 |
| Baseline reef top | -11.3 | 0.0 | 2.3 | 1.8 | 1.3 | -0.1 | -5.1 | -9.1 |
| Full (sea level) | -40 | 5.2 | 8.3 | 6.8 | -12 | -25 | -62.5 | -41.7 |
| Full reef top | -11.3 | 2.3 | 8.3 | 8.5 | 7.9 | 6.4 | 1.3 | -2.7 |

## What the case shows

**Reproduced:**

- **The reef keeps up with the LIG rise.** In every scenario the reef
  catches up with sea level within 1-2 kyr of the highstand and builds a
  flat at sea level, about 2 m in Baseline and 8.5 m in Full.
- **The ranking of the scenarios.** Full leaves the highest LIG deposit
  and the thickest LIG at the crest; Baseline the lowest and thinnest;
  G2A5 lies between them.
- **The two-part workflow.** All scenarios restart from one 400-150 ka
  run, as in the paper.

- **With 0.04 m/ka the preserved reef matches the paper.** Full_k40
  keeps its crest top at +3.8 m (paper +3.5 m) and Baseline_k40 stays
  below present sea level (-2.3 m), as in the paper. The effective
  weathering of the exposed reef is therefore about 40 m/Myr in this
  set-up, not 100.
- **Comparison with the observed reef flat (+2.1 m).** Among the `_k40`
  runs, G2A5 (+2.5 m) is closest, Full (+4.1 m) is 2 m too high and
  Baseline (-2.2 m) is 4 m too low. The paper puts G2A5 below present
  sea level at the crest; here it is above, so the ranking of G2A5
  against the observation differs from the paper's.

**Not reproduced:**

- **At the paper's rate the LIG reef top is lost to weathering.** With
  100 m/Myr applied to every exposed cell for the 110 kyr after the LIG,
  about 11 m are removed. The Full reef flat drops from +8.5 m to
  -2.7 m by 10 ka; Baseline from +2.3 to -9.1 m. The paper keeps the Full
  top at +3.5 m, so its weathering must act more weakly on the reef flat
  than a uniform rate does.
- **The back-reef lagoon is too shallow.** Part 1 fills the back reef to
  about -5 m by 150 ka, so the LIG water depth at well B is 2-4 m instead
  of 17-22 m. The schematic starting profile and the part-1 sea level
  give too little accommodation behind the crest.
- **The thickest LIG is on the slope.** The greatest LIG thickness
  (34 m today, about 50 m laid down) is in the slope apron at 7.3 km,
  not in the reef. It is larger than the paper's 13-25 m in all three
  scenarios, and the scenarios hardly differ there.

The preserved reef height depends as much on the weathering rate as on
the melt scenario: a change from 0.1 to 0.04 m/ka moves the highest LIG
deposit by 6-7 m, more than the difference between Baseline and Full at
either rate. The melt scenarios can be ranked against the +2.1 m reef
flat only once the weathering is fixed independently.

## Files

- `make_case.py`: builds the maps, curves and run files.
- `run_case.py`: runs part 1 if needed, then the scenarios, then the
  comparison.
- `compare_case.py`: computes the measures and draws the figures.
- `maps/`, `curves/`, `<scenario>/run.toml`: generated inputs.
- `Baseline_400_150/output/`: the common part-1 result.
- `<scenario>/output/`: results, systems tracts, LAS wells and
  `comparison.png`; `<scenario>_k40/` the weathering sensitivity.
- `comparison_all.png`: the sections and sea-level curves of all
  scenarios.
