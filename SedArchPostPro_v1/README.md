# SedArchPostPro — 4D viewer and post-processing tools for SedArch models

SedArchPostPro is a desktop application and a set of command-line tools for
**SedArch** stratigraphic models. In one window it shows a model in 4D (3D
surfaces through time, cross-sections, sea-level curve, colour by lithology,
thickness or any property) and runs the post-processing tools: present-day
depth, porosity and permeability, virtual wells, sub-models, average maps,
regridding, Monte Carlo statistics, Wheeler diagrams and systems tracts, fault
throw and growth strata, and export to GPM, ParaView, NetCDF, QGIS and CSV.

It reads SedArch results (`.grid`, `.gridb`) and run files (`.toml`), and
surfaces and models from other programs (X Y Z points, IRAP, Surfer, ESRI
ASCII, ZMAP+, HDF5). Built with **PySide6**, **OpenGL 3.3** and **NumPy**.

![SedArch model in section](sedarchpostpro/docs_src/figures/model_section.png)

The full description of every tool, with figures and equations, is in the
**[User Guide (PDF)](sedarchpostpro/SedArchPostPro_guide.pdf)**.

---

## The window

The window has two tabs:

- **3D Viewer** — the model in 3D with its cross-sections, sea-level curve and
  controls (below).
- **Post-Processing** — a form for every tool (files, options and the parameters the tool
  reads from its TOML file), the command it runs, a log, and a viewer for the
  outputs: maps of `.grid` / `.gridb` files with a time-step slider, wells
  (`.xyz`), HDF5 and NetCDF datasets, figures (`.png`), tables (`.csv`) and
  ParaView files (opened in ParaView).

The two work together:

- A model opened in the 3D viewer becomes the input of every tool
  (**Post-Processing ▸ Use the Open Model as Tool Input**, done for you when a model is
  opened).
- **Show in 3D Viewer** under the output viewer opens a tool's result (a
  `.grid`, `.gridb` or `.hdf5` file) in the 3D viewer.
- The **Post-Processing** menu goes straight to the form of each tool.

Each run is an ordinary `python -m sedarchpostpro <tool>` command, so the
results are the same as from the command line; the parameters are written to
`<output>_parm.toml` beside the output. With the working folder set to
`SedArchPostPro_v1/`, the forms are filled in with the example files and write
to `work/`.

![The Post-Processing tab](sedarchpostpro/docs_src/figures/gui.png)

---

## 3D Viewer

### 3D View
- GPU-accelerated rendering of multi-layer stratigraphic surfaces using OpenGL 3.3 Core Profile
- Per-vertex sediment lithology colour blending (up to 6 end-members)
- Phong lighting with two-sided illumination and smooth normals
- Vertical exaggeration (1× – 100×)
- Transparent sea-level plane that tracks the simulated sea level at each timestep
- Terrain-following grid lines, stratigraphic boundary perimeters, inner/outer bounding frames
- Wireframe overlay toggle

### Movable Overlays (drag anywhere to reposition)
| Overlay | Default Position | Description |
|---------|-----------------|-------------|
| **Sediment Legend** | Top-right | Colour swatches for each sediment; click a swatch to recolour |
| **Ternary Triangle** | Bottom-right | Triangular gradient showing blends of 3 selectable corner sediments; click a corner label to reassign which sediment it represents |
| **XYZ Compass** | Bottom-left | Live orientation indicator that rotates with the camera |
| **North arrow** | Top-left (fixed) | Points to north, turning with the camera; also in the top-right of the XY plan view. North is map north of the grid (the grid's `rotation`, clockwise); the grid convergence of a map projection is not applied |

### Animation Players
| Player | Controls | Drives |
|--------|----------|--------|
| **Timestep** | ⏮ Rewind · ▶ Play / ⏸ Pause | Advances geological time; updates sea level, grid and strati lines |
| **Layer** | ⏮ Rewind · ▶ Play / ⏸ Pause · ⏭ End | Steps through deposited layers; synchronised with Timestep slider |

Both players share the same position counter and remain in sync. **Show all layers** displays every deposited surface from layer 0 up to the current position (stratigraphic build-up).

### 2D Cross-Sections
Three dockable cross-section panels render CPU-side raster images:
- **XY** — plan view (horizontal slice)
- **XZ** — W–E vertical section
- **YZ** — S–N vertical section

All sections update in real time as the timestep changes and support the same lithology colouring as the 3D view.

### Colour
The **Colour** group of the control panel chooses what the surfaces are
coloured by, in the 3-D view and the sections:

| Colour by | Values |
|-----------|--------|
| Lithology (sediment mix) | blend of the sediment colours by fraction (default when there are sediments) |
| Elevation / the surface value | z of each surface (default for imported surfaces) |
| Layer thickness | surface minus the surface below it |
| SED*k* fraction | fraction of one sediment, 0 – 1 |
| Other maps | maps stored with each time step: `ERG_MAP`, `ERG_VX`, `TECTONICS`, `FAULT_THROW`, `EROSION`, `EXHUMATION`, `FAULT_BURIED`, ... in `.grid`/`.gridb`; `EROSION`, `DEPODEPTH`, `WAVE_...`, `ERODABILITY...` in HDF5 models |

Values are shown with a colour map (Viridis, Turbo, Terrain, Bathymetry,
Rainbow, Cool–warm, Grey; **Rev.** reverses it) over their range in all
time steps, or over a range you set (untick **Auto range**). A colour bar
replaces the sediment legend and ternary in the 3-D view (drag it to move it).
A level surface in the 3-D view has exactly the colours of the sections and
the colour bar; the lighting only brightens or darkens slopes a little.

### Sea-Level Curve
A dockable time-series chart shows the simulated sea-level history. Click any point on the chart to jump to that timestep.

### Controls Panel
Left-hand dockable panel exposes:
- Timestep slider + spinbox + Play controls
- Layer slider + Play controls + **Show all layers** checkbox
- Display toggles: sea-level plane, wireframe, grid, inner/outer frames, stratigraphic lines
- Surface opacity slider
- Vertical exaggeration slider
- Camera reset

### Mouse & Keyboard Controls

#### 3D View — Mouse
| Action | Result |
|--------|--------|
| Left-drag | Orbit (azimuth + elevation) |
| Middle-drag / Scroll wheel | Zoom |
| Right-drag | Pan (vertical translation) |
| Left-click on legend swatch | Open colour picker for that sediment |
| Left-click on ternary corner label | Reassign which sediment appears at that corner |
| Left-drag on any overlay | Reposition legend / compass / ternary |

#### Keyboard
| Key | Action |
|-----|--------|
| `R` | Reset camera |
| `W` | Toggle wireframe overlay |
| `A` | Toggle all layers |
| `S` | Toggle sea-level plane |

---


---

## Installation

### Requirements
- Python 3.10 or later
- OpenGL 3.3-capable GPU

SedArchPostPro reads and writes SedArch results with its own code, so it runs without the
SedArch engine.

### Quick start (macOS, Windows, Linux)

Use the launcher for your system. The first run makes a private Python
environment in `.venv` and installs `requirements.txt` into it (a few
minutes); later runs start at once. Because SedArchPostPro then runs in its own
environment, other Python or Qt installs (Anaconda, PyQt) cannot get in the
way.

| System | Start SedArchPostPro |
|--------|----------------------|
| macOS | double-click `run_sedarchpostpro.command`, or `./run_sedarchpostpro.sh [file]` |
| Linux | `./run_sedarchpostpro.sh [file]` |
| Windows | double-click `run_sedarchpostpro.bat`, or `run_sedarchpostpro.bat [file]` |

To rebuild the environment, delete the `.venv` folder and run the launcher
again.

> **Qt platform plugin error** (`Could not find the Qt platform plugin "cocoa"`
> / `"windows"` / `"xcb"`): this happens when another Qt (for example
> Anaconda's Qt 5) is found first. SedArchPostPro makes PySide6 use its own
> plugins, and the launchers avoid the problem completely. On Linux, if `xcb`
> still fails, install the system library: `sudo apt install libxcb-cursor0`.

### Install dependencies by hand
```bash
pip install -r requirements.txt
```

**requirements.txt**
```
PySide6>=6.5
PyOpenGL>=3.1.6
PyOpenGL-accelerate>=3.1.6
numpy>=1.22.0
matplotlib>=3.5
h5py>=3.8
scipy>=1.8
tomli>=2.0; python_version < "3.11"
```

The command-line tools need only NumPy (and h5py for `gpmexport`); the VTK
and NetCDF files are written by SedArchPostPro itself. SciPy is used only to
browse `.nc` files in the window.

> **Windows note:** If `PyOpenGL-accelerate` fails to build, install the
> pre-built wheel:
> `pip install PyOpenGL PyOpenGL-accelerate --extra-index-url https://pypi.org/simple`

---

## Running

Run from `SedArchPostPro_v1/` (the folder that holds `sedarchpostpro/`):

```bash
# The window, with a file picker
python -m sedarchpostpro.gui

# Open a file directly
python -m sedarchpostpro.gui "Example_output/Atoll_With_Rising_Sealevel.gridb"
python -m sedarchpostpro.gui path/to/dispersion.toml
python -m sedarchpostpro.gui path/to/surface.xyz      # or .evg .irap .gri .grd .asc .zmap ...

# Open on the form of a tool, with a working folder
python -m sedarchpostpro.gui --tool rockprops --workdir path/to/project

# A tool from the command line
python -m sedarchpostpro <tool> <arguments ...>
```

---

## Files

| File | What SedArchPostPro shows |
|------|-------------------|
| `.grid` | SedArch result (text): all time steps. A map file (one grid, no `TIME`) is shown as one surface |
| `.gridb` | The same, binary |
| Unknown keyword format | `KEYWORD = value` text of another program, any extension: you say which keyword is which (below) |
| `.toml` | SedArch run file: the initial state of the run (bathymetry, base fractions, start time and sea level). With `continue_from`, the last state of the result it continues |
| `.xyz` `.evg` `.csv` `.txt` `.dat` `.pts` | X Y Z points (EarthVision `.evg` too) |
| `.irap` `.gri` `.irapbin` | IRAP classic ASCII grid, IRAP (RMS) binary grid |
| `.grd` | Surfer grid: ASCII (DSAA), Surfer 6 binary (DSBB), Surfer 7 binary (DSRB) |
| `.asc` | ESRI ASCII grid |
| `.zmap` `.zmp` | ZMAP+ grid |
| `.hdf5` `.h5` `.he5` | HDF5: a stratigraphic model result (all time steps, sediments, sea level), or else its first 2-D grid as one surface |

### Results — `.grid`

```
TITLE = "Model name"
SED_DIAMETERS = 1 0.1 0.01 0.001  ← grain sizes in mm (one per sediment)
CELLSIDE = 100                    ← cell width in metres
XORIGIN = 0                       ← grid origin and rotation (optional)
YORIGIN = 0
ROTATION = 0

TIME = 0                          ← simulation time
SEALEVEL = -50                    ← sea level in metres
BATHYMETRY =                      ← first surface, ny rows of nx values
  5.00  4.59  4.18 ...            ← south row first, values west to east
  ...
SED1 =                            ← sediment 1 fraction grid (ny × nx, sums ≈ 1)
  0.50  0.50 ...
  ...
SED2 = ...

TIME = 3                          ← next time step
SEALEVEL = -48
SURFACE_P3 =                      ← surface at the end of the step: SURFACE_<time>,
  ...                               N = minus, P = plus, p = decimal point
SED1 = ...
...
```

- `!` starts a comment.
- Grid dimensions (`nx`, `ny`) are taken from the data.
- Other grids of a time step (`ERG_MAP`, `TECTONICS`, ...) are kept as maps
  to colour by; standard deviations (`<surface>_STDV`) are skipped.
- Up to **6 sediment end-members** (SED1–SED6) are supported.
- Missing sediment arrays default to zero fraction.

### Results — `.gridb`

Binary form of the same records (little-endian): `SEDGRIDB`, version
(uint32, 1), then records of kind (uint8), keyword length (uint16),
keyword and data. Grids are stored as nx, ny (uint32) and ny rows of nx
float32, south row first. The full layout is in `core/gridfile.py`.

### Run files — `.toml`

SedArchPostPro reads `[grid]` (cellside, xorigin, yorigin, rotation, nx, ny),
`[bathymetry]` (`file` = a `.grid`/`.gridb` map, `values` or `plane`),
`[sediments]` (diameters, base_fractions: a number, a `.grid` map or
`{ values = [...] }`) and `[time]` (start, sealevel or the first entry of
sealevel_curve, as SedArch does). `include` files are merged; keys
already present win. Paths are relative to the folder SedArch is run
from; SedArchPostPro looks for them from the current folder, the run file's
folder and the folders above it. A bathymetry imported from an X Y Z or
IRAP file is resampled as SedArch does it (see below).

### Surfaces from other programs

A surface file is shown as one surface (no sediments, no sea level). The
format is found from the content, so `.txt` or `.dat` can hold any of the
text formats. On opening, SedArchPostPro shows what it found and asks:

- **z is**: an **elevation**; a **depth** (positive downwards), shown
  going down; or **another property**
  (porosity, thickness, ...): give its name and units. A property is shown
  as a flat map coloured by its values, or as relief if you tick **Show
  its values as relief**.
- **Cell side** (scattered points only): the points are resampled on a
  square grid by linear interpolation on their Delaunay triangulation, as
  SedArch imports a bathymetry; nodes outside the points take the value of
  the nearest point. The suggested cell side is about the point spacing.

X Y Z text: the first three numbers of each line, separated by blanks,
tabs, commas or semicolons; lines starting with `#` or `!` and lines not
starting with a number (headers) are skipped; z ≥ 9999900 is null. Points
on a regular lattice are placed on it directly, without resampling.

Grids are shown node for node: rotated IRAP and Surfer 7 grids keep their
rotation, cells that are not square are resampled to square cells of the
smaller increment, null nodes are filled from the nearest defined node and
the grid is cut to the extent of the defined nodes. Grids of more than 800
nodes a side are thinned for display (the status bar says so).

**Show as** (Display group, for one surface) changes how the values are
shown at any time, in the 3-D view and the sections:

| Show as | The surface |
|---------|-------------|
| Elevation (values up) | the values as heights; the axes show them as they are |
| Depth (values down) | the values as depths below 0; the axes count depth positive downwards |
| Flat map | no relief, only the colours |

The surface keeps the colours of its values whatever it is shown as. An
imported surface is drawn fully opaque and without the sea-level plane.

A run file whose `[bathymetry] file` is an X Y Z, `.evg` or IRAP file is
shown with that file resampled on the run's grid, as SedArch does it
(`cellside`, origin, `nx`, `ny` and `rotation` from `[grid]`, those left
out fitted to the data; `z_factor` applied).

### Keyword files of other programs

A file of `KEYWORD = value` records (a `!` starts a comment; a grid is
rows of numbers on the lines after its keyword, south row first) is read
whatever its keywords and extension. SedArch's
keywords are tried first. When they do not find the surfaces, SedArchPostPro lists the
keywords of the file — how often each occurs and whether it holds a
number, numbers, text or a grid — and asks which keyword holds:

| Role | Example | Note |
|------|---------|------|
| Surface of a time step | `TOP`, `HZ`, `SURFACE_*` | needed; `*` patterns, several separated by commas |
| Time | `TIME`, `AGE` | starts a time step; none: each surface is one step |
| Sea level | `SEALEVEL`, `EUSTASY` | |
| Sediment fractions | `SED`, `FRAC` | a prefix: `FRAC1`, `FRAC2`, ... |
| Title, sediment diameters, cell side, X / Y origin, rotation | | the header |

The usual names are filled in already. Other grids of a time step can be
kept as maps to colour by.
**File ▸ Open with Keywords…** (Ctrl+Shift+O) asks for the keywords of any
keyword file, also one SedArchPostPro would read by itself.

### HDF5 — `.hdf5`, `.h5`

- **Model results** with a property × time reference layout (`AGESET`,
  `PROPERTIES_REFERENCES`, `REF_<i>_TOP`, `REF_<i>_SED<k>`,
  `REF_<i>_SEALEVEL`, `XCORNERS` / `YCORNERS`, as in GPM results) are shown with all their time steps: time step *j* is
  surface *j* and the sediment fractions of the layer below it, **as
  preserved at the last time** (after later erosion), with the sea level of
  time *j*. Ages are shown in ka; grain sizes are converted from m to mm.
- **Any other HDF5 file**: its first 2-D numeric dataset is shown as one
  surface; the cell side comes from a `cellside` / `cellsize` / `dx`
  attribute (else 1), and `nodata`, `missing_value`, `_FillValue` or
  `ZNULL` mark nulls.

---


## Export

**File ▸ Export** writes the open model in other formats. The model's
origin, cell side and rotation are kept, so every format sits at the same
world coordinates.

| Menu item | Writes | Open in |
|-----------|--------|---------|
| GPM HDF5… | `<name>.hdf5` | GPM and other programs that read GPM results; SedArchPostPro |
| ParaView / NetCDF… | `<name>.pvd` with `<name>_vts/` (time series), `<name>.vts` (final state) or `<name>.nc` (all steps) | ParaView; NetCDF readers (Python, MATLAB, Panoply) |
| QGIS GeoTIFF… | `<name>_<PROP>.tif`, one per property | QGIS, GDAL, ArcGIS |
| CSV of Properties… | `<name>_<PROP>.csv`, one per property | Excel, Python, GIS (X/Y columns) |
| Image… (Ctrl+E) | PNG / JPEG / BMP of the 3D view | |

**GPM HDF5** has the layout of GPM results: file attributes (`NUMROWS`,
`NUMCOLS`, `ZNULL`, `VERSION` …), a property × time matrix of references
for each property (`REF_<i>_<PROP>` with constants in `REF_<i>_<PROP>_CONST`
and min/max per time in `STATREF_<i>_<PROP>`), `AGESET` / `TIMESET` in
years, corners in world coordinates and sediment diameters in metres.
Properties, in order: `TOP` (element [i, j] is surface j eroded by the
surfaces up to time i), `SED<k>` and `ERODABILITY<k>`, `EROSION`,
`SEALEVEL`, `DEPODEPTH`, then the other maps of the model (for example
waves) and `TOP_SLOPE_X/Y/MAG`. Erosion, depth of deposition and slopes are
worked out from the surfaces when the model does not have them. Nodes
without a value are written as `ZNULL`.

**ParaView**: each time step is a VTK structured grid of the deposited
layers. The point array is `ELEVATION`. The cell arrays are the model's
maps (`SED<k>`, waves, …), `THICKNESS`, `DEPOSITION_TIME`, `LAYER`,
`DOMINANT_SED` and `MEAN_DIAMETER`. `TIME` and `SEALEVEL` are field data.
The sea surface is written as a second part. With a time series, *every n
steps* keeps the files small; the last step is always written.

**NetCDF** (CF conventions): `surface` (the surface of every step),
`horizon` (that surface eroded by all later ones), `thickness` and every
map of the model, each over `time, y, x`, with `x_world` / `y_world`,
`sealevel` and the grid origin, cell side and rotation as attributes.

The GPM, ParaView and NetCDF files are the same as the `gpmexport` and
`modelexport` tools write from the same result.

**QGIS GeoTIFF**: Float32, one band per time step, named `T = <t> ka`.
Rotated grids keep their rotation. The no-data value is −9999. An EPSG code
(for example 32631) can be given, otherwise the coordinates are in metres
with no CRS.

**CSV**: columns `IX, IY, X, Y` (node and world coordinates), then one
column per time step `T=<t>ka`; a cell is empty where there is no value.

For both GeoTIFF and CSV the properties are: `SURFACE` (the surface of the
step), `HORIZON` (that surface eroded by all later ones), `THICKNESS` (the
final thickness of the step's layer), `SED<k>` and the model's other maps.
An imported surface has its value instead (for example `ELEVATION_M`).
Choose all steps or the current one.

---


---

## Tools

| Tool | What it does | Writes |
|------|--------------|--------|
| `fitdepth`    | Fits a model to present-day base, top or isopach surfaces and optionally adds an overburden | grid model |
| `rockprops`   | Adds layer thickness, depth of deposition, burial, porosity and permeability | grid model |
| `wells`       | Extracts virtual vertical wells at given X–Y locations | xyz text |
| `crop`        | Cuts out a rectangular part of a model, optionally a range of layers | grid model |
| `avgmaps`     | Thickness-weighted vertical averages over a range of layers | grid maps |
| `regrid`      | Resamples one property onto a regular 3-D grid of equal cells | plain / grid / GSLIB |
| `modelexport` | Exports a model as ParaView grids, a ParaView time series or NetCDF | .vts / .pvd / .nc |
| `gpmexport`   | Exports a model as an HDF5 file in the GPM layout | HDF5 |
| `mcstats`     | Combines many model runs into mean and standard-deviation models | grid model |
| `wheeler`     | Wheeler diagram, shoreline trajectory, systems tracts and key surfaces along a section | figure, CSV |
| `sedfault`    | Throw, throw rate and growth strata along fault traces | figure, CSV |
| `structure`   | Folds, thrust slip, exhumation and sediment buried under thrusts along a row | figure, CSV |

![Workflow](sedarchpostpro/docs_src/figures/workflow.png)

`python -m sedarchpostpro` without a tool name lists the tools;
`python -m sedarchpostpro <tool> --help` describes a tool, its arguments and an
example parameter file. Every model file may be `.grid` (text) or `.gridb`
(binary). An error stops a tool with one line, `<tool> error: ...`, and exit
code 1.

| Command | Arguments |
|---------|-----------|
| `fitdepth`    | `model.grid params1.toml [params2.toml] result.grid` |
| `rockprops`   | `model.grid parameters.toml result.grid` |
| `wells`       | `model.grid wells.toml result.xyz` |
| `crop`        | `model.grid result.grid [xmin xmax ymin ymax [zmin zmax]]` |
| `avgmaps`     | `model.grid result.grid [m n]` |
| `regrid`      | `model.grid parameters.toml result.gslib` |
| `modelexport` | `model.grid out.pvd [out.vts out.nc ...] [--every n]` |
| `gpmexport`   | `model.grid result.hdf5` |
| `mcstats`     | `stats.grid run1.grid [run2.grid ...]` |
| `wheeler`     | `model.grid out [x0 y0 x1 y1] [--min-thickness t] [--smooth n] [--no-figure]` |
| `sedfault`    | `model.grid traces.toml\|traces.txt out [--offset d] [--tectonics] [--no-figure]` |
| `structure`   | `model.grid out [--row y] [--x x0 x1] [--no-figure]` |

`wheeler` takes a vertical section (default: west to east through the middle
row) and classes every cell of it in every time step as hiatus, preserved
deposit, deposit removed later or erosion; the Wheeler diagram shows them
against time with the shoreline. The systems tract of each step follows from
the shoreline move and the relative sea-level change at the shoreline: FSST
(sea level falling), TST (rising, shoreline moving landward), LST or HST
(rising, shoreline moving basinward, after a fall or after a transgression);
the key surfaces (BSFR, SB, MRS, MFS) are where the tract changes. It writes
`out.png`, `out_tracts.csv` and `out_cells.csv`.

`sedfault` reads fault traces from a run file (its `[[fault]]` traces) or a
text file (x y rows, one block per fault) and measures the displacement on
both sides of each trace (from `FAULT_THROW`, or all tectonics with
`--tectonics`): throw (up side less down side), throw rate, and the thickness
of each layer on the down and up sides with the expansion index. It writes
`out.png`, `out_summary.csv` (each fault and step) and `out_profiles.csv`
(each point along the trace).

`structure` measures a west-east row (default the middle one): for every
horizon the largest dip (the forelimb of a fold), where it is, the width over
which the dip is above half of it, the relief and the largest
`HORIZON_SHIFT`; for every step where the largest `FAULT_THROW` of the row is
(which thrust slipped); and along the row `EXHUMATION` (with `[maps] erosion =
true`) and `FAULT_BURIED`, the sediment buried under thrust sheets (with
`[structure] stack_thrusts`). `--x x0 x1` limits the dips to part of the row.
It writes `out.png`, `out_horizons.csv`, `out_row.csv` and `out_throw.csv`.

### Quick start with the example models

`sedarchpostpro/input/` holds the results of the seven example models
(`<model>.gridb`, from `Example_output/`), parameter files for each of them,
and a second run of the dispersion model for `mcstats`. From
`SedArchPostPro_v1/`, with the dispersion model (61 × 41 nodes, 101 time
steps, 4 sediment types):

```bash
I=sedarchpostpro/input; mkdir -p work
python -m sedarchpostpro fitdepth    $I/dispersion.gridb $I/dispersion_fitdepth_parm.toml work/depth.gridb
python -m sedarchpostpro rockprops   $I/dispersion.gridb $I/rockprops_parm.toml work/post.gridb
python -m sedarchpostpro wells       work/depth.gridb $I/dispersion_wells_parm.toml work/wells.xyz
python -m sedarchpostpro crop        $I/dispersion.gridb work/part.gridb 10 30 10 30
python -m sedarchpostpro avgmaps     $I/dispersion.gridb work/average.gridb 20 80
python -m sedarchpostpro regrid      $I/dispersion.gridb $I/regrid_parm.toml work/sed2.gslib
python -m sedarchpostpro modelexport work/post.gridb work/model.pvd work/model.vts work/model.nc
python -m sedarchpostpro gpmexport   $I/dispersion.gridb work/model.hdf5
python -m sedarchpostpro mcstats     work/stats.gridb $I/dispersion.gridb $I/dispersion_run2.gridb
python -m sedarchpostpro wheeler     $I/dispersion.gridb work/wheeler
python -m sedarchpostpro sedfault    $I/relay_ramp_rift.gridb $I/relay_ramp_rift_faults.txt work/faults
python -m sedarchpostpro structure   $I/thrust_stack.gridb work/structure --x 5000 10000
```

For another model replace `dispersion` with its name (`aggradation`, `atoll`,
`carbonate_mound`, `turbidite_fan`, `vertical_tectonics`,
`fluvial_channels`); models with 3 sediment types use
`rockprops_3sed_parm.toml`. `sedfault` uses the relay ramp rift model
(two overlapping normal faults that link), which is in `input/` with its fault
traces; `structure` uses the thrust stack model (thrusts that slip in turn,
with folded layers and the erosion maps). `sedarchpostpro/input/readme.txt` lists all
files. `sedarchpostpro/docs_src/make_inputs.py` makes the input folder again
from `Example_output/`.

Open `work/post.gridb` in the 3D viewer, or `work/model.pvd` in ParaView to
step through the model as it grows.

### Testing

`verify` runs every tool on all seven example models (`wheeler` and `sedfault`
also on the relay ramp rift model, `structure` on the thrust stack) and compares the results byte for byte
with the reference outputs in `sedarchpostpro/output/`. They are large, so this repository
does not hold them: run `verify --update` once to write them, or copy the folder from
the archived [SedArch_v1](https://github.com/pdhoteg/SedArch_v1/tree/main/SedArchPostPro_v1/sedarchpostpro/output)
(`<model>_<tool>.<ext>`; for `wheeler`, `sedfault` and `structure` the CSV tables):

```bash
python -m sedarchpostpro.verify
```

It prints `85 of 85 results identical to output/` and exits with 0 when all match.
`python -m sedarchpostpro.verify --update` writes the results into
`sedarchpostpro/output/` instead (after a deliberate change of a tool).

---

## Example Models

The repository includes example results for a range of depositional systems. Each comes
twice, with the same data: `<name>.grid` (text) and `<name>.gridb` (binary, about 40 % smaller
and faster to open); the relay ramp rift and the thrust stack come as `.gridb` only.

| Model | Description |
|-------|-------------|
| `Aggradation_No Fluctuating_Sealevel` | Simple layercake aggradation |
| `Atoll_With_Rising_Sealevel` | Carbonate atoll with rising sea level |
| `CarbonateGrowth_Topography_With_Mound` | Carbonate growth on a mound |
| `Dispersion_Two_Cycle_Sealevel_Fluctuation` | Two-cycle sea-level driven dispersion |
| `Example_Turbite_Fan_&_Channels` | Turbidite fan and channel system |
| `Example_Verticle_Tectonics_out` | Vertical tectonics sequence |
| `Fluvial_Channel_Development` | Fluvial channel migration |
| `Relay_Ramp_Rift` | Two overlapping normal faults that link; growth strata in the relay ramp |
| `Thrust_Stack` | Thrusts that slip in turn and stack their sheets; folded layers, erosion and exhumation maps |

---

## Project Structure

```
SedArchPostPro_v1/
├── run_sedarchpostpro.sh        launcher, macOS / Linux (makes .venv on first run)
├── run_sedarchpostpro.command   macOS double-click launcher
├── run_sedarchpostpro.bat       Windows launcher
├── requirements.txt
├── Example_output/              example results (.grid and .gridb; relay ramp rift and thrust stack .gridb only)
└── sedarchpostpro/
    ├── __main__.py              python -m sedarchpostpro <tool>
    ├── verify.py                regression test of the tools
    ├── core/                    what every tool shares
    │   ├── result.py            Result (steps, surfaces, maps) and Grid (node ↔ world)
    │   ├── gridfile.py          reading and writing .grid / .gridb
    │   ├── params.py            TOML parameter files with checks
    │   └── surfaces.py          names of the surfaces (BATHYMETRY, SURFACE_<time>)
    ├── tools/                   one module per tool, and the command line (cli.py)
    │   ├── fitdepth.py … mcstats.py
    │   ├── wheeler.py, sedfault.py, structure.py
    │   └── strat_analysis.py, strata.py   section, Wheeler, tract and fault measures
    ├── export/                  VTK (.vts/.pvd) and NetCDF writers
    ├── model/                   the model as the viewer holds it
    │   ├── data_model.py        GridModel, TimeStep, sediment colours
    │   ├── grid_parser.py       files the 3D viewer opens (results through core/gridfile.py, run files, keyword files)
    │   ├── keyword_map.py       which keyword is which: scan, guess, keyword maps
    │   ├── surface_import.py    X Y Z, IRAP, Surfer, ESRI and ZMAP+ surfaces
    │   ├── triangulation.py     Delaunay resampling of scattered points
    │   ├── hdf5_model.py        HDF5 model results and grids
    │   └── exporters.py         GPM HDF5, ParaView/NetCDF, GeoTIFF, CSV
    ├── gui/                     the window (python -m sedarchpostpro.gui)
    │   ├── app.py               start-up: Qt plugins, OpenGL 3.3, arguments
    │   ├── main_window.py       main window: 3D Viewer and Post-Processing tabs, menus
    │   ├── gl_view.py           OpenGL 3D view, overlays, mouse interaction
    │   ├── section_view.py      cross-sections (XY / XZ / YZ)
    │   ├── settings_panel.py    controls: time step, layers, display options
    │   ├── sea_level_panel.py   sea-level curve
    │   ├── colouring.py         colour modes and colour maps
    │   ├── north_arrow.py       north arrow (3-D view and plan view)
    │   ├── keyword_dialog.py    dialog to choose the keywords of a file
    │   ├── export_dialog.py     options of File ▸ Export
    │   ├── tools_panel.py       the Post-Processing tab: tool forms, log, output viewer
    │   └── result_reader.py     output files for the output viewer (grid files through core/gridfile.py)
    ├── input/                   the seven example models and parameter files
    ├── output/                  reference results of the tools on them (not in the repository)
    ├── docs_src/                user guide and figure sources, make_inputs.py
    └── SedArchPostPro_guide.pdf
```

---

## Architecture Overview

```
GridParser ──► GridModel ──► GLView (OpenGL 3.3)
                 │              │
                 │         2-D overlays (QPainter)
                 │         ├─ Sediment legend  (movable)
                 │         ├─ Ternary triangle (movable)
                 │         └─ XYZ compass      (movable)
                 │
                 ├──► SectionView × 3  (XY / XZ / YZ)
                 ├──► SeaLevelPanel    (time-series chart)
                 ├──► SettingsPanel    (controls)
                 └──► exporters        (GPM, ParaView/NetCDF, GeoTIFF, CSV)

ToolsWorkspace ──► python -m sedarchpostpro <tool>  (separate process)
       │                 └──► result files ──► output viewer / 3D viewer
       └──◄ input file of the model open in the 3D viewer

Signal flow:
  SettingsPanel.stepChanged      ──► GLView, all SectionViews, SeaLevelPanel
  SettingsPanel.layerChanged     ──► GLView (layer player)
  GLView.sedColorsChanged        ──► all SectionViews
  ToolsWorkspace.showInViewer    ──► MainWindow (opens the file in the 3D Viewer tab)
```

### Rendering Pipeline (per frame)
1. **GPU surface meshes** — one VAO/VBO per timestep; vertices carry `[xyz | rgb | normal]`
2. **Lithology colour** — computed CPU-side as weighted sum of SED end-member colours, baked into vertex colour attributes
3. **Phong lighting** — fragment shader applies diffuse + ambient; two-sided
4. **Depth-sorted layers** — earlier layers drawn first at reduced opacity
5. **2-D overlays** — drawn via `QPainter` after `paintGL` completes

---

## Sediment Colour System

| Sediment | Default colour | Typical grain size |
|----------|---------------|-------------------|
| SED1 | Orange | Gravel / coarse |
| SED2 | Yellow | Sand |
| SED3 | Brown | Fine sand / silt |
| SED4 | Grey | Clay / mud |
| SED5 | Sky blue | Carbonate |
| SED6 | Pink | Bioclastic |

Colours are fully user-editable — click any swatch in the sediment legend overlay. Changes propagate immediately to all views and the ternary triangle gradient.

---


---

## License

GNU General Public License v3.0 — see [LICENSE](../LICENSE).

---

## Contributing

Pull requests are welcome. For major changes, please open an issue first to discuss the proposed change.
