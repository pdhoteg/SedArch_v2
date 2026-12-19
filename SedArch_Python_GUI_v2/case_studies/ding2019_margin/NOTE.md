# Ding et al. (2019) source-to-sink margin with landformDynamics

Ding X., Salles T., Flament N., Rey P. (2019). Quantitative stratigraphic
analysis in a source-to-sink numerical framework. Geoscientific Model
Development 12, 2571–2585, doi:10.5194/gmd-12-2571-2019.

This is the first case run with the `[landformDynamics]` module (phases 0 and
1 of `docs/LANDFORM_DYNAMICS_ROADMAP.md`). It is an **interim validation
benchmark**: it will be replaced by SedArch's own cases once the module is
final. Its comparison is with the paper's
statements and with the authors' stored model output for the first 0.5 Myr.

## Set-up

`make_case.py <data folder>` builds `maps/` and `REF/run.toml`. It needs the
published forcing files: the initial surface, the sea-level curve and the
total subsidence map, from the authors' public model repository. Those files
are not part of this repository.

| | paper | REF |
|---|---|---|
| domain | 300 × 200 km, TIN of about 500 m | 301 × 201 nodes at 1 km |
| initial profile | mountain 1000–200 m, plain 200–0 m, shelf 0 to −250 m, slope to −1000 m, basin; uniform along strike | the same surface, resampled, with 0–0.5 m random roughness on land (fixed seed) so that rivers do not run straight on the regular grid |
| time | 30 Myr | 300 steps of 100 ka, 10 sub-steps each |
| sea level | three 10 Myr cosine cycles, 0 to −50 m | the same curve |
| subsidence | thermal, 0 to −613 m in total | the same map, at a steady rate (as the published input applies it) |
| rain | 2 m/a | 2 m/a |
| river incision | stream power, K 2e-7, m 0.5, n 1 | `erodibility` 2e-7, `area_exponent` 0.5, `slope_exponent` 1 |
| alluvial deposition | below a slope of 0.001, a quarter of the load | `floodplain_slope` 0.001, `floodplain_share` 0.25 |
| marine deposition | 5 passes down the slope, 0.4 passed on, fresh deposit diffused at 10 m2/a | `passes` 5, `pass_share` 0.4, `spreading_diffusivity` 10000 m2/ka |
| creep | 0.01 m2/a on land, 0.05 m2/a under the sea | 10 and 50 m2/ka |
| edges | open | `edge = "closed"` (see below) |
| grain sizes | one | one class, 0.1 mm |

Run time: 2.5 to 5 minutes on one core.

```bash
python3 case_studies/ding2019_margin/make_case.py <data folder>
python3 -m sedarch case_studies/ding2019_margin/REF/run.toml
python3 case_studies/ding2019_margin/compare_case.py REF [reference output folder]
```

`compare_case.py` writes `REF/output/comparison.txt` and `comparison.png`.

**Edges.** With open (`"extrapolate"`) edges the run lost 4600 km3 over the
side edges, half of what the rivers brought to the sea. It left a starved
strip about 40 km wide along each side. Over 30 Myr the shelf edge at CS3
retreated, because it was starved and drowned by the subsidence. A margin
that is uniform along strike should have no sediment flux across its
sides, so REF closes the edges. Hardly any deposit reaches the seaward edge in
30 Myr, so closing it there changes little.

## Mass balance

The rivers eroded 9442 km3 and brought 9433 km3 to the sea. Creep moved
532 km3, and nothing left the grid. The landform-dynamics budget closes
(raised 9547.8 = lowered 9547.8 km3).

## Against the paper

The sections are dip lines at y = 40, 70, 100, 130 and 160 km (CS1–CS5),
plus the mean along strike. Surfaces are read in their own frame, with
later subsidence removed.

The measures are:
- **Shoreline:** going seaward, the first node under at least 1 m of
  water.
- **Shelf edge:** the first node seaward of the shoreline where the sea
  floor dips more than 0.5° over the next 2 km. The paper's critical slope
  of 0.025° is gentler than the initial shelf here (0.18°), so on the
  regular grid it marks the shoreline, not the shelf break.
- **Trajectory classes:** taken every 0.5 Myr.

| statement in the paper | REF | verdict |
|---|---|---|
| Key surfaces (sequence boundaries, maximum regressive and flooding surfaces) at about 4.0, 10, 13.5, 20 and 23.5 Myr; sequences 2–4 bounded at 4.0, 13.5, 23.5 Myr | systems-tract analysis (`[sequence]`): SB + MRS at 4.1, 14.2 and 23.6 Myr, BSFR at 10.0 and 20.0 Myr | agrees (within 0.7 Myr) |
| Shoreline: descending regressive 0–4, 10–13.5, 20–23 Myr; transgressive 5–10, 15–20, 25–30 Myr; descending transgressive 4–5, 13.5–15, 23–25 Myr | CS3 spans: DR 0–4.5, 10–12, 20–23; T 4.5–7.5, 15–18.5, 25–29.5 (ascending regressive near each highstand: 8.5–10, 18.5–20); DT 13–15, 23–25. The class matches in 43–48 of 60 windows on CS1–CS5 and 48 of 60 on the strike mean | agrees |
| Shelf edge: descending 0–5.5, 10–13, 20–22.5 Myr; ascending 5.5–6.5, 13–16.5, 22.5–25.5 Myr; transgressive 6.5–10, 16.5–20, 25.5–30 Myr | class matches in 23–30 of 60 windows on CS1–CS5. Most mismatches are in the ascending and transgressive phases: during transgressions the 0.5° rule picks up the steep fronts of the lowstand deltas on the shelf | partly |
| Shelf edge progrades at least 10 km between cycles | strike mean 239 → 244 → 255 → 255 km at 0, 10, 20, 30 Myr (5, 11, 0 km) | partly |
| Sediment flux per unit width (Fig. 5d): 0.7 rising to 2.0 km2/Myr by 6.5 Myr, 1.6 at 10 Myr, up to 2.8 before 23.5 Myr, then 1.5; peaks at 24.0 and 26.5 Myr | CS3: 0–0.5 for 0–2 Myr (most of the early load stays on land), then mostly 1.1–3.2 to 14 Myr, 0.5–2.2 later, 0.6–1.1 after 26 Myr | magnitude agrees; the early rise comes about 1.5 Myr late, and the late peaks are not reproduced |

### With the measures of `[sequence]`

REF also measures CS1–CS5 and three points on CS3 with the dip sections of
`[sequence]` (`sections.csv`, `points.csv`; `docs/FILE_FORMATS.md`,
section 4t). These follow Ding et al.'s own rules: the shoreline is where
the surface last falls below sea level along the section, and the shelf
edge is the first steepening of more than 0.025° basinward of it. Over
the same 0.5 Myr windows, with a move under 500 m counted as stationary:
- the shoreline class matches the paper in 52, 56, 49, 54 and 54 of 60
  windows on CS1–CS5;
- the shelf-edge class matches in 30, 31, 27, 31 and 32 of 60;
- with a steepening of 0.25° and smoothing of 2 cells, worked out again
  from the section profiles, the shelf edge keeps to the break of the
  shelf-slope clinoforms. It progrades on CS3 from 238 to 253 km over
  the run, but its class matches in only 10–15 of 60 windows. The
  paper's automatic shelf-edge classes therefore behave like the 0.025°
  rule, which also picks the fronts of the deltas on the shelf.

## Against the authors' stored output at 0.5 Myr

The authors' repository holds only the first 0.5 Myr of the run. That
output was interpolated from its TIN to the 1 km grid and averaged along
strike:
- the surfaces differ by 12 m RMS;
- the shelf and slope (x ≥ 160 km) match within a few metres;
- the uplands (x 20–140 km) are lowered 6–9 m in REF against 2.3–3.5 m in
  the reference, 2 to 2.5 times faster.

The cause of that faster lowering is not settled. Possible causes are:
- the coarser grid;
- the roughness added on land, which starts many small closed depressions;
- how discharge is computed on the TIN.

## Limitations

- Regular 1 km grid instead of a 500 m TIN. Ding's critical slope of
  0.025° (`shelf_break_angle` of `[sequence]`) also picks the fronts of
  the deltas here. The ad hoc measure of `compare_case.py` (0.5° over
  2 km) and a steepening of 0.25° keep to the shelf break.
- Edges closed (see above).
- The marine deposit fills each node up to sea level before passing load
  on. With the paper's low marine creep (0.05 m2/a), the delta fronts stay
  very steep, several hundred metres over one cell. The shelf edge measure
  is sensitive to this.
- The subsidence is applied at a steady rate, as in the published input,
  not on a McKenzie curve.
- The 640 MB result file is not stored: rerun the case to rebuild it.
