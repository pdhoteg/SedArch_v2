# SedArch Paleobathymetry

Builds paleobathymetry maps (the water depth a horizon was deposited in) from present-day horizon maps by 3D backstripping: decompaction, Airy or flexural isostasy, McKenzie or oceanic thermal subsidence, and sea level, tied to paleo-water-depth data from wells and facies maps, with Monte Carlo uncertainty. The restored surfaces are written as SedArch_v1 start surfaces (`BATHYMETRY` `.grid` or `.xyz`) with the matching run settings.

It is a standalone tool with a GUI in the browser: **Input** forms that write the setup file, **Processing** with maps, a decompacted cross-section and well plots, and **Output**.

This README is the user guide. For the method, every setup key and the validation, see [docs/METHOD.md](docs/METHOD.md).

## 0. Install

Python 3.11 or newer with NumPy. SciPy is optional and recommended (better regridding of point maps).

```bash
cd SedArch_Paleobathymetry
pip install -e ".[full]"        # or: pip install -r requirements.txt
```

The tool also runs without installing, from this folder: `python -m paleobathy ...`. After `pip install`, the same commands work from anywhere as `sedarch-paleobathy ...`.

| Path | Content |
|---|---|
| `paleobathy/` | the code: `core.py` (method, setup, outputs), `maps.py` (map formats), `form.py` (setup file), `app.py` (GUI), `cli.py` |
| `examples/margin/` | a synthetic passive margin with its true answer and results |
| `docs/METHOD.md` | method, setup file reference, validation, limits, sources |
| `tests/` | `python -m pytest tests` |
| `tools/make_example.py` | rebuilds the example |

## 1. What you need

| Data | Needed? | Notes |
|---|---|---|
| Present-day depth (or elevation) maps of your horizons | required | at least two: the present seabed and a base (e.g. top basement); one per age you want restored |
| Age of each horizon, Ma | required | |
| Lithology of each interval | required | a mix of built-in rocks (shale, sandstone, limestone, ...) as numbers or sand-fraction maps |
| Sea level at each age | recommended | a number or map per horizon, or a eustatic curve file |
| Tectonic subsidence | recommended | a McKenzie rift (β found from the data), oceanic crust age, or your own subsidence maps |
| Paleo-water-depth observations | optional, valuable | wells with biostratigraphy, clinoform heights, environment calls; the result is tied to them |
| Facies maps | optional | each facies code limits the water depth where it occurs |
| Porosity–depth data from wells | optional | to fit your own compaction trends |

Maps can come straight from your interpretation software. The app reads plain text grids, SedArch_v1 `.grid`, NumPy `.npy`, ESRI ASCII `.asc`, Surfer ASCII `.grd`, ZMAP+, IRAP classic and scattered X Y Z points. They don't need to share a grid: each is resampled onto the model grid.

## 2. Start the app

```bash
python -m paleobathy --app
```

The app opens in your browser on a new, blank setup. To open an existing setup instead:

```bash
python -m paleobathy examples/margin/margin.toml --app
```

It loads the file, runs it and shows the result. Options: `--port 8765` picks the port, `--no-browser` only prints the address. The app runs on your machine only (`127.0.0.1`); stop it with Ctrl+C in the terminal.

The window has three tabs, used in order:

1. **Input**: the setup, in forms. It is saved as a `.toml` file.
2. **Processing**: the result, as maps, a cross-section and well plots. Settings here recompute at once.
3. **Output**: write the files.

## 3. Try the example first

Open `examples/margin/margin.toml` (**Open .toml…** on the Input tab, or on the command line as above). It is a synthetic passive margin with a known answer (see [the example's README](examples/margin/README.md)).

* On **Processing**, pick the miocene horizon and switch the layer between *Backstrip only (before ties)* and *Paleo water depth*: the four wells correct a tilt the backstrip was not told about.
* Set isostasy to *flexural* and watch the shelf edge move.
* Press **▶ Play through time** to step the decompacted section from the pre-rift to today.

## 4. Build your own setup on the Input tab

Press **New**. The left column lists the sections; the right column shows the setup file as it will be written, updated as you type. The number next to a section counts its entries.

### 4.1 Map fields

Every input that can vary across the map has the same control:

1. **Type selector**:
   * *Not set*: the default is used, or the item is left out.
   * *Constant value*: one number everywhere.
   * *Map file, detect the format*: the format is found from the file. This works for most files.
   * *Map file: ESRI ASCII grid*, etc.: name the format when detection fails, e.g. a ZMAP+ file with an unusual extension.
2. **Path** and **Browse…**: the file browser starts next to your setup. Double-click a file to choose it.
3. **×** (scale factor): multiplies the values. Use **−1** when your software exports depths as negative numbers (elevations), or to turn elevation into depth.
4. **Preview**: shows a thumbnail, the format, size, value range and extent, and the size the map will have on the model grid. A warning here means the map cannot be put on the grid; read it before you run.

### 4.2 Project & grid

* **Cell size** is required, in m.
* **X/Y of node (0, 0)** and **Nodes along x/y**: leave them blank to take the grid from the first horizon's map. Set them to cut out a window or to use a coarser grid than your maps. Point maps (X Y Z) have no grid of their own, so give at least the cell size; the extent then comes from the points.
* **Output folder**: blank means `<setup name>_out` next to the `.toml`.

Plain text and `.npy` maps carry no coordinates, so they must already be the size of the model grid.

### 4.3 Horizons

List them youngest first: the present seabed at the top, the base at the bottom. **+ Add below** inserts after the selected one; **↑ ↓** reorder; **Delete** removes. For each horizon:

* **Name** and **Age, Ma**. Ages must increase downwards.
* **Present-day surface given as** depth (m, positive down) or elevation (positive up), and its **map**.
* **Sea level then**: m above present sea level. Leave it *not set* to take it from the sea-level curve (or 0 without one). A map is allowed where the regional level varied.
* **Lithology of the interval below**: add rocks from the list and give each a fraction or a map (e.g. a sand-fraction map). Fractions are normalised, so `shale 1, sandstone 1` is a 50/50 mix. The base needs no lithology.
* **Optional**: tectonic subsidence since that age (overrides the thermal model), dynamic topography, and a shelf-edge pin (the water depth at which the shelf edge is held).

### 4.4 Lithologies

The built-in compaction trends are listed under *Built-in lithologies*. To use your own, **+ Add lithology** and give surface porosity φ0, decay length c and grain density; a name that matches a built-in replaces it.

To fit a trend from wells, choose a **porosity–depth data** file (two columns: depth in m, porosity as a fraction or %) and press **Fit**. The app shows the exponential, linear and two-term fits with R². **Use the exponential fit** copies φ0 and c into the form.

### 4.5 Sea level

Choose a curve file of `age_Ma level_m` lines (any published eustatic curve, or a regional one). The table shows which horizons take their level from the curve and which have their own.

### 4.6 Isostasy

* **Airy**: each column floats on its own. Fast; good for wide basins.
* **Flexural**: the load is spread by an elastic plate of thickness Te. Te can be a number or a map (e.g. thinner under the rift).
* **None**: no isostatic correction, e.g. to compare with a model run without isostasy.

### 4.7 Tectonic subsidence

* **None**: use only the subsidence maps given on the horizons, if any.
* **McKenzie rift**: give the end of rifting and β. *Auto* finds β in each column from the backstripped base, which is the usual choice. A number or a β map is also accepted. The thermal constants can be left blank.
* **Oceanic crust (GDH1)**: give a map of the present crustal age.

### 4.8 Observations

Each row is one paleo-water-depth observation: a name, the horizon, X and Y (m, in the grid's coordinates) and its kind:

* *Depth ± sd*: a water depth with its uncertainty;
* *Depth range*: a minimum and maximum;
* *Environment*: e.g. `outer_neritic` (50–150 m) or `upper_bathyal` (150–500 m);
* *Planktonic %*: the planktonic foraminifera percentage, converted to depth.

**Paste rows…** takes lines of `name, horizon, x, y, depth, sd` copied from a spreadsheet.

### 4.9 Facies maps

A facies map holds integer codes on one horizon. For each code give a water-depth range or an environment. The result is kept within the range of the facies at each cell.

### 4.10 Ties & uncertainty

* **Kriging range**: how far an observation's correction reaches, m.
* **Backstrip error sd**: how much the backstrip itself is trusted, m. Smaller values let the observations move the map less.
* **Shelf-edge slope**: the slope used to find the paleo-shelf edge.
* **Monte Carlo**: the number of runs and the spread of each input (sea level, porosity, decay length, subsidence, Te, horizon depth). Leave runs at 0 while you work; uncertainty is run on request.

### 4.11 Check, save, run

* **Check inputs** reads every map and reports the grid size, origin, horizons and output folder, or the first problem in plain words, e.g. *horizons[1]: give depth or elevation*.
* **Save .toml** (or **Save as…**) writes the setup. Paths in the file are relative to it, so the folder can be moved with its maps. The *● unsaved* mark shows unsaved changes.
* **Run backstrip ▶** runs the setup and opens Processing. It does not need a saved file.

## 5. Check the result on the Processing tab

* **Horizons** (left): pick the age to view.
* **Map** (centre): choose the layer: paleo water depth, paleo elevation, the backstrip before ties, the tie correction, uncertainty, the inputs (present depth, subsidence, β, Te) and the rock properties of the interval below (porosity, density, sedimentation rate). The shoreline is drawn as black dots and the shelf edge in orange. Wells are coloured by misfit: green under 5 m, amber under 25 m, red above. Hover for values; click to move the section line.
* **Section**: the decompacted column at the selected age, along x or y, coloured by unit or by porosity. It can be flattened on any horizon.
* **Horizon summary**, **Column history** at the clicked cell, and the **Observations** table (backstrip, target and final value at each well).
* **Settings** (left): isostasy, Te, densities, subsidence scale, rift age and β, sea level and shelf-edge pin of the selected horizon, and the tie settings. Each change recomputes in a fraction of a second.

Things to look at:

* **Is the shelf edge below sea level?** If it stands above sea level, Te may be too large, or sea level or subsidence off. The summary warns you.
* **Large tie corrections** mean the backstrip and the wells disagree. Check the well's horizon and depth, the sea level at that age, and the subsidence.
* **Run uncertainty** adds the Monte Carlo spread (sd, P10 and P90 layers) when runs are set on the Input tab.

When the settings are right, press **Keep in the setup** to copy them to the Input tab, then save the `.toml` there.

## 6. Write the results on the Output tab

1. **Output folder**: type it or **Browse…** to a folder.
2. Tick the groups to write:
   * *SedArch_v1 start surfaces, .grid*: one `<horizon>_bathymetry.grid` per horizon, on the model grid;
   * *SedArch_v1 start surfaces, .xyz*: the same as points, for a SedArch_v1 run on another grid;
   * water depth, elevation and backstrip maps; uncertainty; rock properties; tectonics; `summary.json`; `report.html`.
3. Tick **Monte Carlo uncertainty** to include P10/P90 (slower).
4. **Write outputs**. The files written are listed, the SedArch_v1 snippet is shown, and **Open report.html** opens the read-only report.

The report is a single HTML file with the data built in. It opens in any browser without the app, so you can send it to colleagues.

## 7. Start a SedArch_v1 run from a restored horizon

The snippet (`sedarch_v1_snippet.toml`) has the lines to paste into a SedArch_v1 run file:

```toml
[grid]
cellside = 2000

[bathymetry]
file = "paleocene_bathymetry.grid"

[time]
start = -66000   # ka, paleocene
sealevel = 120   # m at the start, paleocene
```

One horizon is uncommented; the others are listed as comments. Copy the `.grid` file next to the run file. For a run on a different grid (cell size, origin or rotation), use the `.xyz` file instead: SedArch_v1 triangulates it onto its own grid.

The surfaces are elevations relative to present sea level. A run must therefore start with its sea level at the horizon's level, which is why the snippet sets `sealevel`. If you change one, change the other.

## 8. Troubleshooting

| Message or symptom | What to do |
|---|---|
| *give depth or elevation* | a horizon has no surface map: choose one on the Horizons section |
| *expected N values, found M* | the file is cut short or not the format chosen: try *detect the format*, or check the export |
| *binary Surfer grids are not read* | save the grid as Surfer ASCII (DSAA) |
| A text or `.npy` map has the wrong size | these carry no coordinates and must match the model grid: export with coordinates (ESRI, Surfer, ZMAP+, IRAP or X Y Z) instead |
| The map looks upside down or negative | set × to −1, or switch depth/elevation |
| *horizons must go from youngest to oldest* | fix the ages or reorder the horizons |
| Preview shows a different extent than expected | check the units (m) and the origin in Project & grid |
| The page says *Input error* after Run | the message under the toolbar names the field; Run again after fixing it |
| The browser shows nothing | check the terminal for the address; another program may use port 8765: start with `--port 8766` |

Without SciPy installed, point maps are interpolated by inverse distance and null cells take the map's mean. Install SciPy (`pip install scipy`) for triangulation and nearest-neighbour filling.
