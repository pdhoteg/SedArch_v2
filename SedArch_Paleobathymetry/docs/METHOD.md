# Paleobathymetry: method and setup reference

A forward model starts from a surface, the bathymetry. For most marine runs that surface is a paleobathymetry map: the sea floor at the start age. When you calibrate a run you compare it with surfaces at later ages, which are paleobathymetry maps too. Water depth controls where waves work, where carbonates grow, where sediment is stored and how far it travels, so an error in the starting bathymetry spreads through the whole run.

`paleobathy` builds these maps from present-day data: depth maps of horizons from seismic, their ages and lithologies, and whatever paleo-water-depth (PWD) evidence you have. It writes start surfaces for SedArch_v1 (`.grid` maps and `.xyz` points), uncertainty maps and a report. A GUI covers the whole job in three tabs: **Input** builds the setup in forms and writes the TOML, **Processing** shows every map, a decompacted cross-section that steps through time and the misfit at each well, and recomputes as soon as you change a setting, and **Output** writes the files you pick.

```bash
python -m paleobathy examples/margin/margin.toml          # write maps and report.html
python -m paleobathy examples/margin/margin.toml --app    # the GUI, with this setup loaded
python -m paleobathy --app                                # the GUI on a new, blank setup
```

For a step-by-step walkthrough of the app, see the [user guide](../README.md).

## Background: how paleobathymetry is built

| Approach | Idea | Good for | Weakness |
|---|---|---|---|
| Scaled present bathymetry | multiply today's water depth by a fraction | small areas, short times | assumes the basin shape never changed |
| Structure surface | use the horizon's present structure, shifted so its shelf edge is at sea level and scaled | a quick first map | ignores later subsidence and loading |
| Isopach | thick overlying interval = deep, thin = shallow | broad shallow-marine and syn-rift basins | assumes the top surface was flat (circular) |
| Facies / biofacies | depositional environment or benthic foraminifera give a depth range | anchoring any method; wells | ranges are wide and differ between basins |
| Clinoform geometry | decompacted clinoform height approximates water depth at the toe | progradational margins | the rollover is not always at the shoreline |
| Backstripping / backtracking | remove younger sediment, decompact the rest, undo isostatic loading, add back tectonic subsidence and sea level | any basin with depth maps | needs a subsidence model or PWD control |
| Forward stratigraphic modelling | tune the model until its strata match | testing a hypothesis | slow; non-unique |

The first three are the quick approximations that petroleum-systems tools have long offered. The backstrip is the physical method, set out by Steckler & Watts (1978) and Sclater & Christie (1980) and used by pyBacktrack, PALEOSTRIP and commercial basin-modelling tools. One such tool, ZetaWare's Trinity, has an automatic tool of this kind: Airy loading, McKenzie thermal subsidence, optional flexure, and beta and tectonic-subsidence maps as by-products. Its documentation adds a practical check: with too stiff a plate the restored shelf edge rises above sea level. SINTEF's PWD module calibrates the result to micropaleontological estimates. Stratya2D (Nalinakumar et al. 2024) backstrips one well with Monte Carlo errors and carries the result along a 2D seismic section by regression. BasinVis 2.0 (Lee et al. 2016, 2020) backstrips wells, interpolates the subsidence into maps and fits compaction trends to porosity data, but takes paleo water depth as an input. The present module backstrips every column of the depth grids instead, and offers the same per-well history plot and horizon flattening. Facies, biofacies and clinoforms supply the observations, and a backstrip is only as good as its ties to them.

This module combines these: a 3D backstrip, conditioned to all kinds of PWD observation, with the quick approximations alongside for comparison.

## Method

For each horizon of age `t` and each column:

1. **Decompaction.** The sediment above the horizon is removed. The sediment below rises to the surface and expands: each lithology follows Athy's law, `porosity = phi0 * exp(-z / c)`, on its solid fraction. The interval is cut into sublayers (default 20) and solved layer by layer. Solid thicknesses are conserved.
2. **Isostasy and tectonics.** The water-loaded tectonic subsidence of the base (Steckler & Watts 1978) is

   ```
   Y = W + S - L(S) - dSL * rho_m / (rho_m - rho_w)
   ```

   with `W` water depth, `S` sediment thickness, `dSL` sea level relative to present and `L` the sinking under the sediment load: `sum(solids * (rho_grain - rho_w)) / (rho_m - rho_w)` for local (Airy) isostasy, or that load filtered by a thin elastic plate for flexure. With one elastic thickness the plate is solved by FFT (`D k^4` response, mirrored edges). With a Te map it is solved by finite differences, `del2(D del2 w)` with the twisting terms of a plate of varying rigidity, by conjugate gradients preconditioned with the FFT solution; a 250 × 250 grid takes about a second. `Y` now, less the tectonic subsidence since `t`, gives `W` at `t`. Where a surface is above sea level it carries no water load, so `W` is scaled by `(rho_m - rho_w) / rho_m`. Dynamic topography, which the mantle supports rather than isostasy, comes off `W` directly.
3. **Tectonic subsidence since `t`** comes from, in order: a `subsidence` map on the horizon; McKenzie (1978) thermal subsidence after rifting, with a given beta or with beta found in every column (see below); oceanic age-depth (GDH1, Stein & Stein 1992); or none.
4. **Ties to observations.** At every observation the misfit (observed minus backstripped) is spread over the map by simple kriging, with an exponential covariance of range `range` and a prior backstrip error `model_error`. A depth range (biofacies) only pulls the map back into the range. Facies maps then clip each facies to its depth range. A horizon can also pin its paleo-shelf edge to a chosen depth.
5. **Uncertainty.** Monte Carlo over surface porosity, decay length, sea level, subsidence, elastic thickness, horizon depth and the observations (drawn within their errors and ranges). The spread of the runs, plus the kriging variance, gives the `sd` map, and P10/P90 = result ∓ 1.28 sd. The central map is the deterministic result.

### Beta from the backstrip

With `beta = "auto"` the base horizon is taken as the pre-rift surface at its paleo sea level. Its backstripped tectonic subsidence is syn-rift plus thermal subsidence to date:

```
Y(beta) = synrift * (1 - 1/beta) + e0 * beta/pi * sin(pi/beta) * (1 - exp(-rift_age / tau))
```

This is solved for beta in every column. The thermal subsidence since each horizon's age follows from that beta. Defaults are `e0` = 3200 m, `tau` = 62.8 Ma and `synrift` = 4300 m, the McKenzie syn-rift term for a 35 km crust and a 125 km lithosphere. Use about 3400 m for a 31 km crust. Beta and tectonic-subsidence maps are written as by-products.

### The paleo-shelf edge

On every restored map the tool marks the shelf edge: cells gentler than `shelf_slope` (default 1°) next to a steeper, deeper cell, shallower than 500 m. The panel shows its median depth.

- **As a check:** a shelf edge well above sea level usually means the elastic thickness is too large, or the sea level or subsidence is off.
- **As a constraint:** `shelf_edge_depth` on a horizon shifts its map so the edge sits at that depth.

## Input

One TOML file, written by hand or by the GUI's Input tab. Paths are relative to it. Lengths are in m and ages in Ma. Depths are positive down from present sea level.

A grid is a number (the same everywhere), inline rows, or a map file: `{ file = "top.asc" }`. The format is found from the file's extension and first lines; give `format` to name it. `z_factor` multiplies the values, e.g. `-1` to turn depths into elevations.

| `format` | File |
|---|---|
| `text` | plain rows of numbers, south row first, already the size of the model grid |
| `sedarch_grid` | SedArch_v1 `.grid`: `NX`, `NY`, `CELLSIDE`, `XORIGIN`, `YORIGIN`, `ROTATION` header and one named grid |
| `npy` | NumPy array (nx, ny), the size of the model grid |
| `esri` | ESRI ASCII grid (`.asc`): `ncols`, `nrows`, `xllcorner` or `xllcenter`, `cellsize`, `NODATA_value` |
| `surfer` | Surfer ASCII grid (`.grd`, `DSAA`); binary Surfer grids are not read |
| `zmap` | ZMAP+ ASCII grid (Petrel, Kingdom, etc.) |
| `irap` | IRAP classic ASCII grid (RMS, Petrel) |
| `xyz` | scattered X Y Z points (`.xyz`, `.csv`, `.pts`), e.g. picks or a SedArch_v1 `.xyz` |

Gridded formats with coordinates are resampled bilinearly onto the model grid; points are triangulated (linear inside, nearest outside); null cells are filled from their nearest neighbour. Rotated grids are read as points. The model grid is set in `[project]`; whatever it leaves out (origin, size) comes from the first horizon's map.

### `[project]`

| Key | Default | Meaning |
|---|---|---|
| `cellside` | required | m |
| `title` | file name | |
| `output` | `<file>_out` | output folder |
| `x_origin`, `y_origin` | from the first map, else 0 | world coordinates of node (0, 0), m |
| `nx`, `ny` | from the first map | nodes along x and y |
| `sublayers` | 20 | decompaction sublayers per interval |

### `[isostasy]`

`mode` = `"none"`, `"airy"` (default) or `"flexural"`; `mantle_density` (3330), `water_density` (1030), `elastic_thickness` (10000 m; a number or a grid, e.g. thin under the rift and thick under the craton), `youngs_modulus` (7e10 Pa), `poisson` (0.25).

### `[[lithologies]]`

Built in (surface porosity, decay length m, grain density kg/m³; Sclater & Christie 1980): `shale` 0.63/1960/2720, `sandstone` 0.49/3700/2650, `shaly_sandstone` 0.56/2560/2680, `chalk` 0.70/1400/2710, `gravel` 0.40/4000/2650, `salt` 0/–/2160 (no compaction); `mud` and `sand` as shale and sandstone. Also from published trends, as collected in the BasinVis 2.0 library: `limestone` 0.513/1929/2710, `dolomite` 0.304/4618/2870 and `carbonate` 0.417/2498/2710 (Schmoker & Halley 1982); `clay` 0.775/1251/2700 and `silt` 0.755/1091/2680 (Kominz et al. 2011, deep marine); `siltstone` 0.457/864/2680 (Gallagher & Lambeck 1989). Their grain densities are typical values. Add or override with `name`, `surface_porosity`, `decay_length`, `grain_density`.

#### Fitting a compaction trend

`porosity_data = "phi.txt"` on a lithology fits `surface_porosity` and `decay_length` to measured porosity: a text file of `depth_m porosity` rows (fraction or percent). Values given outright still win. To see the fits first:

```
python -m paleobathy phi.txt --fit-compaction
```

prints the exponential `phi0 exp(-z/c)`, linear `phi0 - z/c` and two-term exponential fits with their R², as BasinVis does. Only the exponential is Athy's law, so only it is used.

### `[[horizons]]`

Youngest first. The first is the present seabed and the last is the base, which is not compacted.

| Key | Meaning |
|---|---|
| `name`, `age` | age in Ma, increasing downwards |
| `depth` or `elevation` | present-day grid |
| `lithology` | interval below this horizon: `{ shale = 0.6, sandstone = { file = "sand.txt" } }`, solid fractions (normalised) |
| `sea_level` | level at the age, m above present (default 0); a number, or a grid where a regional level or a geoid change varies across the map |
| `subsidence` | tectonic subsidence since the age, m (grid); overrides `[thermal]` |
| `shelf_edge_depth` | pin the paleo-shelf edge at this water depth |
| `dynamic_topography` | dynamic topography then minus now, water-loaded, m (number or grid); positive means the surface stood higher, so the water was shallower |

### `[sea_level]`

`curve = "sea_level.txt"`: a text file of `age_Ma level_m` rows (`#` for comments, commas in a `.csv`). Horizons with no `sea_level` of their own take the curve's value at their age. Use any published eustatic curve, or a regional one.

### `[thermal]`

`model = "mckenzie"` with `rift_age` (end of rifting, Ma) and `beta` (number, grid or `"auto"`), optional `e0`, `tau`, `synrift`. These three can instead come from the lithosphere, as in PALEOSTRIP: give any of `lithosphere` (m, default 125000), `crust` (m, 35000), `alpha` (1/K, 3.28e-5), `mantle_temperature` (deg C, 1333), `diffusivity` (m2/s, 8.04e-7) and `crust_density` (2800). The mantle and water densities come from `[isostasy]`. An `e0`, `tau` or `synrift` given outright still wins. Or `model = "gdh1"` with `crust_age` (present age of oceanic crust, grid).

### `[[controls]]`

PWD observations on a horizon at `x`, `y` (m). Give one of:

* `value` and `sd`: a measured depth, from a well or a clinoform;
* `min` and/or `max`: a depth range;
* `environment`: a named range, one of `emergent` (−50..0), `coastal` (−5..5), `shoreface` (0..20), `inner_neritic` (0..50), `outer_neritic` (50..150), `shelf` (0..150), `upper_bathyal` (150..500), `middle_bathyal` (500..1500), `lower_bathyal` (1500..3500) or `abyssal` (3500..6000). These are textbook ranges; calibrate them for your basin.
* `planktonic_percent`: depth = exp(3.58718 + 0.03534 %P) (Van der Zwaan et al. 1990), sd 30% unless given.

### `[[facies]]`

`horizon`, `map` (integer codes) and `classes = { 1 = [0, 150], 2 = "upper_bathyal" }`. The result is clipped to the range of each code.

### `[conditioning]`

`range` (5000 m), `model_error` (50 m), `shelf_slope` (1°).

### `[uncertainty]`

`realizations` (0 = off), `seed`, `sea_level_sd` (m), `porosity_sd` (relative), `decay_sd` (relative, log-normal), `subsidence_sd` (relative), `elastic_thickness_sd` (relative, log-normal), `depth_sd` (m, one shift per horizon).

## Output

For every horizon except the seabed, in the output folder:

| File | Content |
|---|---|
| `<h>_water_depth.txt` | paleo water depth (m, positive down) |
| `<h>_elevation.txt` | paleo elevation vs present sea level |
| `<h>_bathymetry.grid` | the same as a SedArch_v1 map: `NX`, `NY`, `CELLSIDE`, `XORIGIN`, `YORIGIN` header, then `BATHYMETRY =` and the rows, south first |
| `<h>_bathymetry.xyz` | the same as X Y Z points in world coordinates, one per node; SedArch_v1 triangulates them onto its own grid, so a run can use another cell size, origin or rotation |
| `<h>_backstrip.txt` | water depth before the ties to observations |
| `<h>_porosity.txt`, `<h>_density.txt` | mean porosity and water-saturated bulk density (kg/m³) of the interval just below the horizon, at the horizon's age (all horizons but the deepest) |
| `<h>_sedimentation_rate.txt` | decompacted thickness of that interval over its duration, m/Ma |
| `<h>_column.npz` | the decompacted column at the horizon's age: `elevation` of every horizon below, and `porosity` and `density` of every interval, arrays (n, nx, ny) |
| `<h>_sd.txt`, `<h>_p10.txt`, `<h>_p90.txt` | uncertainty (P10/P90 with Monte Carlo on) |
| `<h>_realizations.npy` | all Monte Carlo water-depth maps, (n, nx, ny) |
| `beta.txt`, `tectonic_subsidence.txt` | by-products of the thermal model |
| `elastic_thickness.txt` | the Te map, when one is used |
| `summary.json` | ranges, shelf-edge depth and the misfit at each observation |
| `sedarch_v1_snippet.toml` | `[grid]`, `[bathymetry]` and `[time]` (`start` in ka, `sealevel`) lines to start a SedArch_v1 run on a restored horizon |
| `report.html` | the app page with the data built in, read-only; open it in any browser |

Elevations are relative to present sea level, so a run that starts on a horizon must start its sea level at that horizon's `sea_level`. The snippet does this. A run has one sea level, so where a horizon's sea level is a map, the `.grid` and `.xyz` hold the elevation under the map's mean level, which keeps every water depth.

## The GUI

`python -m paleobathy setup.toml --app` serves the page on `127.0.0.1:8765` (`--port`, `--no-browser`) with that setup loaded and run; `python -m paleobathy --app` opens a blank one. It needs nothing beyond NumPy and the standard library. SciPy, when installed, triangulates point maps and fills null cells from their neighbours; without it points are inverse-distance weighted and nulls take the map's mean.

### 1 · Input

**New**, **Open .toml…**, **Save .toml** and **Save as…** work on the setup file. The live TOML is shown beside the forms, so the file is always what you see. Sections:

* **Project & grid**: title, cell size, origin and size (blank: from the first map), sublayers, output folder.
* **Horizons**: add, delete and reorder; name, age, the present-day surface as depth or elevation, sea level, the lithology mix of the interval below, and the optional subsidence, dynamic topography and shelf-edge pin.
* **Lithologies**: the built-in trends, your own, and a **Fit** of a porosity–depth file that fills in φ0 and c.
* **Sea level** (curve file), **Isostasy** (Te as a number or a map), **Tectonic subsidence** (none, McKenzie with β auto, a number or a map, GDH1), **Observations** (depth ± sd, a range, an environment or planktonic %; rows can be pasted), **Facies maps** and **Ties & uncertainty**.

Every grid input has a type selector: not set, a constant, or a map file in any format above (or detected). **Browse…** opens a file browser; **Preview** shows the map, its format, size, value range and extent, and whether it lands on the model grid. **Check inputs** reads every map and reports the grid; **Run backstrip ▶** runs and opens Processing. Errors are shown in words, e.g. which horizon lacks a surface.

### 2 · Processing

* **Horizons**: pick the age to look at.
* **Map layers**:
  * the result, as water depth or elevation;
  * the backstrip before the ties, and the tie correction;
  * uncertainty: sd, P10, P90;
  * inputs: present depth, subsidence since the age, tectonic subsidence now, beta, the Te map;
  * the interval below the horizon: porosity, bulk density and decompacted sedimentation rate;
  * the three quick approximations, for comparison.
* **On the map**: the shoreline (black dots), the shelf edge (orange) and the observations, coloured by misfit (green under 5 m, amber under 25 m, red above). Hover for values; click to move the section line.
* **Section**: the decompacted column at the selected age along x or y, with water and sea level. It can be flattened on any horizon and coloured by unit or by porosity. **Play** steps from the oldest horizon to the present.
* **Column history**: at the clicked cell, paleo water depth through time (with P10–P90 bars when Monte Carlo is on) and the tectonic subsidence of the base. This is the classic 1D well subsidence plot, available at every cell.
* **Settings**: isostasy, elastic thickness (with a Te map, its mean: a change scales the map), densities, subsidence scale, rift age and beta, sea level (with a map, its mean: a change shifts the map) and shelf-edge pin per horizon, kriging range and error, and the quick-look factors. Each change recomputes; a 60 × 40 grid with six horizons takes about 0.1 s.
* **Run uncertainty** adds the Monte Carlo spread. **Keep in the setup** copies these settings back into the Input forms (save the TOML to keep them).

### 3 · Output

Pick the output folder and the groups to write: SedArch_v1 `.grid` start surfaces, `.xyz` points, the water-depth maps, uncertainty, rock properties, tectonics, `summary.json` and `report.html`; and whether to run the Monte Carlo uncertainty. **Write outputs** lists the files written, shows the SedArch_v1 snippet and links the report.

## Validation

* **Hand results** (`tests/test_core.py`):
  * Airy unloading and sea-level loading match the closed-form results.
  * Decompaction conserves solids to 1e-4.
  * A flexural plate with no rigidity, or under a uniform load, gives the Airy result.
  * The finite-difference plate with a uniform Te map matches the FFT solution to 1% of the peak deflection, and conserves the load with a varying one.
  * Porosity and density at the surface match Athy's law integrated by hand; the compaction fit recovers the trend it was made from.
  * Beta inversion returns the beta it was given.
* **Synthetic margin** (`examples/margin`): built forward with Airy isostasy, compaction and McKenzie subsidence, plus a 0–60 m regional tilt since 23 Ma that the backstrip is not told about.
  * The backstrip recovers beta within 0.06.
  * It recovers water depth within 12–38 m rms. The 36–38 m on the miocene and oligocene is the hidden tilt.
  * The four wells cut that to 13–14 m. The true depth falls inside P10–P90 everywhere.
  * Switching to flexure lifts the restored shelf edge 300–550 m above sea level, which is how the shelf-edge check flags a wrong elastic thickness.

## Limits

* Porosity is reversible in the backstrip, so the effect of uplift and erosion on compaction is ignored. Eroded sections must be added back as their own interval.
* Tectonics not in the thermal model must come in as `subsidence` or `dynamic_topography` maps, or through the observations.
* The plate has free, mirrored edges and no breaks: a Te map can thin a plate but not break it.
* There is no faulting or lateral movement; restore structure before backstripping. BasinVis estimates dip-slip rates from the difference of subsidence at a footwall and a hanging-wall well; the column-history plot at two cells gives the same numbers.
* Kriging assumes one covariance range for the whole map, and facies clipping can leave steps at facies boundaries.

## Sources

* Steckler, M. S. & Watts, A. B. (1978), Subsidence of the Atlantic-type continental margin off New York, *EPSL* 41.
* Sclater, J. G. & Christie, P. A. F. (1980), Continental stretching: an explanation of the post-mid-Cretaceous subsidence of the central North Sea Basin, *JGR* 85.
* McKenzie, D. (1978), Some remarks on the development of sedimentary basins, *EPSL* 40.
* Stein, C. A. & Stein, S. (1992), A model for the global variation in oceanic depth and heat flow with lithospheric age, *Nature* 359.
* Van der Zwaan, G. J. et al. (1990), Planktonic/benthic foraminifera ratios as a depth indicator, *Marine Geology* 95.
* [pyBacktrack](https://pybacktrack.readthedocs.io/) (Müller et al. 2018, *G-Cubed*) and the [pyBacktrack 1.5 preprint](https://egusphere.copernicus.org/preprints/2026/egusphere-2026-3680/egusphere-2026-3680.pdf).
* Colleoni, F. et al. (2021), [PALEOSTRIP v1.0](https://gmd.copernicus.org/articles/14/5285/2021/): a user-friendly 3D backtracking software to reconstruct paleo-bathymetries, *GMD* 14 ([code](https://github.com/flocolleoni/PALEOSTRIPv1.0)).
* [3D flexural backstripping of NW Australia and Liberia margins](https://hal.univ-lorraine.fr/hal-04065973), on Airy versus flexural errors and emergent topography.
* [Paleobathymetry in structurally active regions](https://www.searchanddiscovery.com/abstracts/html/2015/90217ice/abstracts/2203072.html), on the limits of the isopach method.
* [Clinoform-based paleo-water depth](https://meetingorganizer.copernicus.org/EGU2020/EGU2020-21495.html) and [differential compaction of clinothems](https://eprints.whiterose.ac.uk/150460/8/The%20effects%20of%20differential%20compaction%20of%20shelf-edge%20trajectories%20and%20clinothem%20geometries.pdf).
* [USGS benthic foraminiferal biofacies depth zones](https://pubs.usgs.gov/of/2011/1274/of2011-1274_plates_folder/of2011-1274_plate18.pdf).
* [SINTEF SEMI Palaeo-Water Depth module](https://sintef.no/en/software/palaeo-water-depth-reconstruction-semi-pwd).
* Nalinakumar, H., Makuluni, P. & Clark, S. R. (2024), Stratya2D: kinematic backstripping and decompaction enhanced by image-based 2D horizon integration, *1st ASEG DISCOVER Symposium*, Hobart ([code](https://github.com/harikrishnannalinakumar/Stratya2D)).
* Lee, E. Y., Novotny, J. & Wagreich, M. (2016), BasinVis 1.0: a MATLAB-based program for sedimentary basin subsidence analysis and visualization, *Computers & Geosciences* 91; and (2020), Compaction trend estimation and applications to sedimentary basin reconstruction (BasinVis 2.0), *Applied Computing and Geosciences* 5 ([code](https://github.com/jonovotny/BasinVis/tree/2.0-beta)).
* Schmoker, J. W. & Halley, R. B. (1982), Carbonate porosity versus depth, *AAPG Bulletin* 66; Kominz, M. A. et al. (2011), Lithology dependence of porosity in slope and deep marine sediments, *Basin Research* 23; Gallagher, K. & Lambeck, K. (1989), Subsidence, sedimentation and sea-level changes in the Eromanga Basin, *Basin Research* 2.
* Waltham, D. et al. (2000), Error estimation in decompacted subsidence curves, *AAPG Bulletin* 84.
* [ZetaWare Trinity](https://www.zetaware.com/products/trinity) and its support note "Creating Paleo-bathymetry Maps".
