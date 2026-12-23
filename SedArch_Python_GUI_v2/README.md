# SedArch v2.0.0

**Sedimentary architecture forward modelling, with a desktop GUI**

SedArch simulates how sedimentary basins fill over geological time. On a 2-D grid it
models sediment dispersion, channel flow (with rework and sub-basin filling), carbonate
and in-situ growth, wave energy, sea-level change, vertical tectonics and kinematic
faults, and records the deposits of every time step as a layered stratigraphy.

This repository holds the simulation engine (`sedarch/`, Python) and a **PySide6 GUI**
to build, run, visualise and compare simulations.

The [user manual](docs/USER_MANUAL.md) ([PDF](docs/USER_MANUAL.pdf)) explains every process
and structural regime with a worked example.

New in v2 is the carbonate platform module (`[carbonatePlatform]`, user manual section 9;
examples 93 to 111). Stored results (`result.gridb`) are not in the repository: running an
example or a case study writes its result. Comments in some run files name the folder
`SedArch_Python_GUI_v1`; run them from this folder.

---

## Contents

- [Features](#features)
- [Requirements](#requirements)
- [Installation](#installation)
- [Quick Start](#quick-start)
- [Project Structure](#project-structure)
- [Workflow](#workflow)
- [File Formats](#file-formats)
- [Examples](#examples)
- [Command Line](#command-line)
- [Keyboard Shortcuts](#keyboard-shortcuts)
- [License](#license)

---

## Features

| Category | Details |
|---|---|
| **Processes** | Dispersion · Channels (rework, sub-basins) · Growth (water clarity, carbonate factory presets) · Waves · Wave currents · Sheet flow · Tides · Stream power (orographic rain) · Bedrock units · Hillslope diffusion · Pelagic rain · Slope failure · Karst · Cementation · Organic matter (TOC) · Sea level · Tectonics · Faults (linkage, lateral motion, fold profiles, folding of buried layers, thrust stacking, thrust sequences) · Salt · Flexure · Thermal subsidence · Compaction · Backstripping |
| **Ensembles and calibration** | one run file run many times with some of its values changed (Latin hypercube, grid, Morris or a list), several at a time; measures of each member (thickness, volume, sand fraction, net-to-gross, shoreline, misfit to an observed isopach or horizon) and which values they depend on most (Morris mu* and sigma, rank correlation); calibration to observations by a Nelder–Mead simplex search |
| **Synthetic seismic and wells** | after the run, the deposits turned into porosity, velocity and density (rock physics per sediment) and written as synthetic seismic lines or volumes (SEG-Y, normal incidence, Ricker wavelet) and well logs (LAS: porosity, velocity, density, impedance, age, lithology and the synthetic trace) |
| **Provenance** | sediment tagged by where it came from (the basement and what is eroded from it, each channel source, growth, pelagic rain, bedrock units; named sources): maps of the part of each step's deposit from each source, source volumes in the log, source logs in the synthetic wells and measures per source |
| **Facies, net-to-gross and sand bodies** | the deposit of every step classed by user rules (grain fractions, water depth, bed thickness) into named facies; net-to-gross, net thickness and connected sand bodies after the run (the part of the net in the largest body), facies logs in the synthetic wells |
| **Checkpoints and restarts** | the full state of a run written at chosen steps; a stopped run continues from any of them, or a finished one runs on to a later time, with the same result byte for byte as a run without a stop |
| **Sediment budget** | the log of every run ends with how much each process raised and lowered the surface; `[budget]` adds, for every step, process and grain class, the volume added to or taken from the deposit (a CSV table and the run totals in the log) |
| **Sequence stratigraphy** | `[sequence]` measures the shoreline of the whole grid in every step, names the systems tract of the step (falling-stage, lowstand, transgressive, highstand) from the relative sea-level change at the shoreline and the move of the shoreline, picks the key surfaces (BSFR, SB, MRS, MFS) and maps the accommodation, A/S and the tract of every layer |
| **Stability control** | every run records how many increments each explicit scheme (dispersion, hillslope, salt, sheet flow, stream power, growth, tides, slope failure) needed and used, the diffusion number it reached against its limit and the calls cut short by a cap, and warns at the end; `[stability]` sets the largest diffusion number of an increment, raises the caps, or stops the run when a cap is reached |
| **Input** | TOML run files; maps as `.grid`; bathymetry, horizons and fault traces from interpretation exports in world coordinates (X Y Z points, IRAP grids, fault-stick and trace tables) on a grid that can be placed and turned (`xorigin`, `yorigin`, `rotation`) |
| **Output** | `.grid` (text) or `.gridb` (binary) results, with optional erosion and exhumation maps; export for ParaView (`.pvd`, `.vts`), as NetCDF (`.nc`) and for reservoir and mapping programs (Eclipse corner-point grid `.grdecl` with porosity, facies and net, ZMAP+ and CPS-3 horizon grids, `.csv` and `.xyz` tables); synthetic seismic (`.sgy`) and wells (`.las`); sediment budget and systems tracts (`.csv`); ensemble measures and sensitivity (`.csv`); PNG export at 200 dpi |
| **GUI** | PySide6 (Qt 6): TOML editor with curve editors, runner with live preview, batch runs, result check against the expected result, viewer, run comparison |
| **Visualisation** | 9 plot types: maps, cross-sections, time series, strat columns, net-change maps |
| **Speed** | Optional numba compilation: the 160 × 100-node examples run in seconds to a few minutes |
| **Precision** | Double precision by default; `SEDARCH_PRECISION=32` computes in single precision, bit for bit reproducible, with or without numba |

---

## Requirements

| Package | Minimum version |
|---|---|
| Python | 3.9 |
| NumPy | 1.23 |
| PySide6 | 6.4 (GUI only) |
| Matplotlib | 3.6 (GUI only) |
| Numba | 0.59 (optional) |

With numba, dispersion and channel profiles are compiled and run many times faster; without
it the same code runs in plain Python with the same results.

---

## Installation

```bash
cd SedArch_v2/SedArch_Python_GUI_v2

# optional: a virtual environment
python -m venv .venv
source .venv/bin/activate        # Linux / macOS
.venv\Scripts\activate           # Windows

pip install -r requirements.txt  # numpy, PySide6, matplotlib, numba
```

> **Windows Store Python:** if you see `DLL load failed while importing QtCore`, install
> Python from [python.org](https://www.python.org/downloads/) instead.

---

## Quick Start

```bash
# GUI
python sedarch_gui.py
python sedarch_gui.py examples/04_birdsfoot_lobes/run.toml   # open a run file

# Command line
python -m sedarch examples/04_birdsfoot_lobes/run.toml
# writes examples/04_birdsfoot_lobes/output/result.gridb
```

---

## Project Structure

```
SedArch_Python_GUI_v2/
├── sedarch_gui.py          # GUI application
├── sedarch_check.py        # measures and summary figure of a result
├── sedarch/                # simulation engine
│   ├── cli.py, __main__.py # command line: python -m sedarch run.toml
│   ├── model/              # Simulation (step loop), ModelInput (parameters),
│   │                       # measures, ensembles and calibration, synthetics,
│   │                       # provenance, facies
│   ├── io/                 # TOML reader, .grid / .gridb reading and writing,
│   │                       # SEG-Y and LAS files
│   ├── core/               # sediment columns, grid operations, geometry
│   └── processes/          # waves, wave currents, dispersion, channels,
│                           # sheet flow, tides, stream power, hillslope, basins,
│                           # growth, pelagic rain, slope failure, karst,
│                           # cementation, organic matter, bedrock units, salt,
│                           # backstripping, tectonics, faults, isostasy,
│                           # compaction
├── examples/               # 111 depositional-system examples
│   ├── <NN_name>/          # run.toml, maps/, curves/, NOTE.md, output/
│   ├── make_examples.py    # builds the example inputs
│   ├── run_examples.py     # runs them, several at a time
│   ├── check_examples.py   # measures and summary figures
│   └── structure_analysis.py # folds, thrusts and erosion along a row
└── docs/
    ├── USER_MANUAL.md      # user manual: processes, structures, workflow (+ .pdf)
    ├── FILE_FORMATS.md     # run files, maps, results, ensembles, SEG-Y, LAS
    └── ENGINE.md           # engine layout, step loop, Python API
```

Each run writes its result to the `output` path given in its run file.

---

## Workflow

### ✏ Input Editor tab

Build or edit a TOML run file. The raw TOML text (bottom of the tab) is the
file; the form fields above it are a convenient way to change the common keys.

| Section | Editable parameters |
|---|---|
| **General** | `title` · `output` (`.grid` or `.gridb`) · `step_count` · `step_duration` (ka) · `start` (ka) |
| **Grid** | `cellside` (m) · bathymetry from a map file (`file`) or a `plane` (`z0`, slopes, `nx`, `ny`) |
| **Sediments** | number of sediment types, `diameters` (mm) and `base_fractions` |
| **Sea Level** | initial `sealevel` and an interactive `sealevel_curve` editor |
| **Dispersion** | `diffusivity` (or the old `factor`, shown as a diffusivity) and `level_curve` of the first `[[dispersion]]` group |
| **Growth** | `factor` and `sed_id` of the first `[[growth]]` group |
| **Raw TOML** | the whole file: channels, waves, tectonics, faults, further groups, comments |

**Apply Fields to TOML** writes the fields you changed into the TOML text, one key at a
time; everything else in the file (other groups, comments, `include` curves) is kept.
**Read TOML into Fields** does the reverse after you edit the text. *Save* applies the
changed fields, checks that the text is valid TOML, and writes the file.

**Curve editors** — a table with a live chart. Rows can be added, removed and edited, or
loaded from a curve file (`curve = [[x, y], ...]`, as in `examples/*/curves/`). An edited curve
is written into the run file as an inline array.

Paths in a run file are relative to the run folder: the project folder for the examples
(their paths read `"examples/<name>/maps/..."`) and for files kept in an `input/` folder
(`"input/maps/..."`), otherwise the run file's own folder.

---

### ▶ Run tab

Execute the simulation and watch it progress in real time.

1. Browse for a `.toml` run file (or it is filled in after saving from the Editor). The *Run Folder*,
   from which the file's relative paths are taken, is filled in from it and can be changed.
2. Click **▶ Run** — the engine starts in a background thread so the UI stays responsive.
3. The **progress bar** and **elapsed timer** update every step.
4. The **live topography preview** (right panel) refreshes after every step — shoreline contour dashed.
5. All simulation output is captured in the **Log** panel.
6. On completion the result is loaded in the Visualizer and checked in the **Check** tab.
7. **⬛ Stop** stops after the current step; the steps written so far stay in the output file.

A run in the GUI writes the same output file as `python -m sedarch` run from the run folder.

---

### Copy a run as a new project

**File → Copy Run as New Project…** copies the run file open in the editor into a folder
you choose, with every file it names: maps go to `maps/`, curves and included files to
`curves/`, other files (a `continue_from` result, imported surfaces) to `data/`, and its
`NOTE.md`. The paths in the copies are rewritten for the new folder and the result goes to
`output/`. The new run file opens in the editor, ready to change and run — an easy way to
start from an example or from any earlier run.

---

### 🔎 Check tab

Judge a result against what it should show. After every run from the Run tab (or with
**File → Check Result…**, or *Check Selected* in Batch Run) the tab shows:

| Panel | Content |
|---|---|
| **Measures** | time span, sea level, deposit volume, net erosion, area with > 1 m deposit, maximum thickness, composition, shoreline position and its advance or retreat, slope on the deposit |
| **Expected result** | the `NOTE.md` beside the run file: setting, nearest real-world analog and what to check. **Edit Note…** writes or changes it for any run |
| **Summary figure** | initial and final surface with the shorelines, net deposit thickness, deposit composition, and a west–east and a south–north section coloured by composition with time lines |

The section lines can be moved (in km) and the figure saved as PNG, PDF or SVG. The same
measures and figure are available on the command line:

```bash
python sedarch_check.py examples/08_ooid_ramp/output/result.gridb --png summary.png
```

---

### ⏩ Batch Run tab

Run several run files, one after another or in parallel.

1. **Add Files…** or **Add Folder…** (every TOML file with an `output` in the folder and its
   subfolders); **Run → Add Current Run File to Batch** adds the file open in the editor.
2. Order them with ▲ ▼ and set **Runs at a time**: 1 runs them in turn, in list order (use
   it when a run continues from the result of the one before); more run them in parallel.
3. **▶ Run All** — each file runs as `python -m sedarch` from its own run folder. The table
   shows each run's status, step and time; the log of the selected run is shown below.
4. With **Write summary figure** on, each result gets its measures (in the log) and a
   summary figure beside it (`summary.png`, or `<result>_summary.png`).
5. Double-click a run (or *Check Selected*) to open it in the Check tab; *Open in Editor*
   opens its run file. **⬛ Stop** stops the runs in progress.

Run All runs the files not done yet; when all are done it runs them all again.

---

### 📊 Visualize tab

Load any `.grid` or `.gridb` result and explore the full time sequence interactively. The
sediment diameters are read from the file (`SED_DIAMETERS`).

| Plot type | Description |
|---|---|
| **Topography Map** | 2-D colour map + shoreline contour; scrub with time slider |
| **Sediment Maps** | surface fraction of each sediment type |
| **E–W Cross-Section** | Centreline elevation profiles, multiple timesteps overlaid |
| **N–S Cross-Section** | Same, perpendicular direction |
| **Sea Level & Shoreline** | Dual-axis time-series: sea level (m) and shoreline position (km) |
| **Grain-Size Timeseries** | Surface sediment fractions at grid centre through time |
| **Strat Column** | Marine vs. terrestrial exposure history at grid centre |
| **Net Change Map** | Final − initial topography (red/blue diverging scale) |
| **Overview** | Six-panel summary dashboard |

Controls: time slider · colormap selector · shoreline / grid toggles · **Export PNG** (200 dpi) · Matplotlib navigation toolbar (zoom, pan, save).

---

### ⚖ Compare tab

Load two results (Run A and Run B) and compare them side by side.

| Plot type | Description |
|---|---|
| **Topography Maps** | Side-by-side colour maps at the same timestep |
| **Cross-sections** | Both runs' centreline profiles overlaid |
| **Sea Level & Shoreline** | Combined time-series on one chart |
| **Grain-size** | Two-panel grain-size timeseries |
| **Difference Map** | A − B elevation + distribution histogram |

A single **synchronised timestep slider** steps both runs together.

---

## File Formats

A run is described in a TOML file:

```toml
title = "A trivial example of dispersion"
output = "output/result.gridb"  # .grid (text) or .gridb (binary)

[grid]
cellside = 100  # m

[bathymetry]
file = "maps/bathymetry.grid"  # or values = [...], or plane = {...}

[sediments]
diameters = [10, 1, 0.1]  # mm
base_fractions = [0.34, 0.33, 0.33]

[time]
start = -1000  # ka
step_duration = 20  # ka
step_count = 10
sealevel = -100  # m
sealevel_curve = { include = "curves/sealevel.toml" }

[[dispersion]]
diffusivity = 1000  # m2/ka, of 1 mm sand
level_curve = { include = "curves/disp_level.toml" }
```

Process groups are `[[dispersion]]`, `[[growth]]`, `[[channel]]`, `[[wave]]`,
`[[tectonics]]` and `[[fault]]` (as many of each as needed); `continue_from` continues an
earlier result. Unknown keys are errors.

Dispersion is diffusion down the slope for several grain sizes at once; it keeps the mass
of each size, and finer sizes move more easily (`docs/FILE_FORMATS.md`, section 4z4). Its
old key `factor` still works: `diffusivity` = 10000 × `factor`.

Waves are given by their height and period in deep water. They bend over the sea floor,
lose power to its friction, break in shallow water and carry sediment down the slope of the
bed (Bailard 1981); their energy map is in W/m. `[wave_fronts]` `transport = "shoreface"`
follows them in detail instead: they also carry each sediment size towards the shore, at a
much longer run time (`docs/FILE_FORMATS.md`, section 4z5).

A result (`.grid`) holds a header (`TITLE`, `SED_DIAMETERS`, `CELLSIDE`, `XORIGIN`, `YORIGIN`,
`ROTATION`) and one block per step: `TIME`, `SEALEVEL`, the surface (`BATHYMETRY`, then
`SURFACE_<time>`), `SED1..n` and the optional maps (`TECTONICS`, `FAULT_THROW`, `WAVE_*`).
Grids are written as `ny` rows, south first. A `.gridb` result holds the same in binary
(32-bit floats).

See [`docs/FILE_FORMATS.md`](docs/FILE_FORMATS.md) for the complete reference.

---

## Examples

[`examples/`](examples/README.md) holds 60 runs (160 × 100 nodes of 100 m, most of them
50 steps of 2 ka), one per classic depositional setting, each with its nearest real-world
analog and what to check:

| Group | Examples |
|---|---|
| Alluvial and fluvial | coalescing alluvial fans · braided gravel plain · meandering river |
| Deltas and coasts | river-dominated delta · wave-dominated delta · tide-influenced delta · macrotidal estuary · strandplain · longshore spit · sheetflood fan delta · compacting mud delta |
| Carbonates | ooid ramp · rimmed shelf · atoll · mixed reef–river shelf · pinnacle reefs · fringing reef cut by fan deltas · karstified platform · carbonate factory ramp · cemented platform top |
| Deep water | basin-floor turbidite fan · gullied slope · fan-delta collapse · pelagic drape and CCD · silled-basin source rock |
| Tectonic basins | half-graben lake · thrust-front foreland wedge · pull-apart trough · relay ramp · flexural sag · offset fans on a strike-slip fault · listric rollover · blind thrust fold · footwall uplift · piggy-back basin · detachment fold · thrust range and foreland · flexural foredeep · orographic range rain · critical-taper wedge · trishear folded layers · thrust stack · salt withdrawal minibasins · backstripped shelf margin |
| Eroding land | cuesta scarp retreat |
| Sea level | forced regression · transgression · highstand–lowstand cycles · incised valley fill |
| Ensembles and calibration | delta supply ensemble (what moves the shoreline) · delta calibration (supply, subsidence and sea level from observations) |
| Seismic and wells | synthetic seismic margin (shelf-margin clinoforms in SEG-Y lines and LAS wells) |
| Provenance | rift provenance fans (footwall fans, axial river and dip-slope stream tracked in the fill of a half-graben) |
| Facies and net-to-gross | shoreface facies cycles (shoreface, shelf and channel sands, net-to-gross and connected sand bodies through two sea-level cycles) |
| Checkpoints and restarts | gulf rift checkpoints (a linked-fault rift run written in four restartable parts) |
| Stability control | ria stability control (steep valley walls, slope dispersion and a slow-mud tide, with the increments that keep the schemes stable) |
| Export, budget and import | deltaic reservoir export (corner-point grid, horizon grids and layer table) · shelf sediment budget (each grain class by process and step through a sea-level cycle) · imported fault interpretation (a half-graben on a UTM grid from interpreted fault traces and a depth horizon) |
| Sequence stratigraphy | shelf systems tracts (a bay-head delta through a stillstand, a fall, a lowstand, a rise and a second stillstand, with its tracts and key surfaces) |

Each folder holds the run file, its maps and curves, a note, and the result with a summary
figure (`output/summary.png`: maps, thickness, composition and two sections; for the
ensemble examples `members.csv` and `sensitivity.csv` or `best.csv`; with synthetics also
the `.sgy` and `.las` files and `output/seismic.png`; with provenance
`output/provenance.png`; with facies `output/facies.png`).
`examples/check_examples.py` prints measures to compare with the analog. See
[`examples/README.md`](examples/README.md) for the full table, run times and how to run them.

---

## Command Line

Run from the project folder:

```bash
# One run
python -m sedarch examples/10_lagoon_ring/run.toml

# Several in turn (a run with continue_from reads the result of the one before)
python -m sedarch stage_1.toml stage_2.toml
```

Each result goes to the `output` file of its run file. Relative paths are taken from the
current folder (from the run file's folder when the environment variable `SEDARCH_RUN_RELATIVE` is set).

Any value of a run file can be changed on the command line (`--set`), measures of the
result written at the end (`--measures`), and a run file run many times as an ensemble or
a calibration (`--ensemble`):

```bash
python -m sedarch examples/25_compacting_mud_delta/run.toml \
  --set "dispersion[1].factor=0.05" --set "output='my_runs/d/result.gridb'"
python -m sedarch --ensemble examples/50_delta_supply_ensemble/ensemble.toml
python -m sedarch --ensemble examples/51_delta_calibration/ensemble.toml
python -m sedarch --restart examples/55_gulf_rift_checkpoints/output/result_30.ckpt \
  examples/55_gulf_rift_checkpoints/run.toml
```

The second runs 40 members of a delta, four at a time, and writes `members.csv` (the values
and measures of each member) and `sensitivity.csv` (which values move the shoreline, the
sand fraction, ...) to `examples/50_delta_supply_ensemble/output/ensemble/`. The third
searches the sand supply, subsidence and sea level that fit observations of the same delta
(sand fraction, shoreline, an isopach and a horizon map) and writes the best fit to
`best.csv`. Add `[synthetic]` with `[[seismic]]` lines and `[[well]]` logs to a run file
(example 52) to look at its result as seismic and wells in any seismic or log viewer, and
`[provenance]` with names for the sources (example 53) to see where the deposit came from
in the `PROV_<NAME>` maps, and `[[facies]]` rules (example 54) to class the deposit into
named facies with net-to-gross and connected sand bodies. The fourth goes on from the
checkpoint that a run with `[checkpoint]` wrote after step 30 (example 55) to the same
result as the run without a stop; with a larger `step_count` it runs a finished run on.
The log of every run ends with a stability table: a warning names the scheme and what to
change, e.g. `[stability] diffusion_number = 0.2` for more increments of the diffusions or
`cap_factor` for a cap that was reached (example 56). `export = "output/model.grdecl"` writes
the final layers for reservoir programs, or the whole run for ParaView (`.pvd`) or as NetCDF
(`.nc`) (example 57); `[budget]` writes the volume of each grain class every process added
or took away in each step (example 58); fault traces and horizons can come from
interpretation files (`trace = { file = "faults.csv", name = "F1" }`, example 59);
`[sequence]` names the systems tract of each step and maps it (example 60). See section 6,
7, 4n, 4o, 4p, 4q, 4r, 4s and 4t of [`docs/FILE_FORMATS.md`](docs/FILE_FORMATS.md).

The engine can also be used from Python, with a callback after every step (see
[`docs/ENGINE.md`](docs/ENGINE.md)):

```python
from sedarch.model.simulation import Simulation

sim = Simulation("examples/08_ooid_ramp/run.toml",
                 step_callback=lambda step, total, time, top, sealevel: False)
sim.run()
```

---

## Keyboard Shortcuts

| Shortcut | Action |
|---|---|
| `Ctrl+N` | New run file |
| `Ctrl+O` | Open TOML run file |
| `Ctrl+S` | Save current file |
| `Ctrl+Q` | Quit |
| `F5` | Start simulation |

---

## License

GNU General Public License v3.0 — see [LICENSE](LICENSE).

---

_Built with [NumPy](https://numpy.org/), [PySide6](https://doc.qt.io/qtforpython/),
[Matplotlib](https://matplotlib.org/) and [Numba](https://numba.pydata.org/)._
