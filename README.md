# SedArch v2

SedArch v2 is the development line of the Python SedArch that follows
SedArch_v1, the version described in the SedArch paper (2027). SedArch_v1 stays
unchanged as the paper version; new processes are added here.

This repository holds **only the files that are new or changed** with respect to
SedArch_v1. It is applied on top of a SedArch_v1 checkout, so it stays small and
the paper version stays reproducible.

| | |
|---|---|
| Base | SedArch_v1, commit `51cef30` |
| Layout | paths as under `SedArch_Python_GUI_v1/` in SedArch_v1 |
| List of files | `FILES.txt` |
| Licence | GNU GPL v3 (`LICENSE`) |

The repository layout is only the overlay layout. Your own working copy can be
organised in any way, for example as one plain folder with v2 applied.

## Using v2

1. Clone both repositories side by side:

   ```bash
   git clone https://github.com/pdhoteg/SedArch_v1.git
   git clone https://github.com/pdhoteg/SedArch_v2.git
   ```

2. Copy the v2 files over the v1 tree:

   ```bash
   SedArch_v2/apply_v2.sh SedArch_v1
   ```

   The script warns if the v1 checkout is not at the base commit. Changed v1
   files are replaced by full copies; new files are added; nothing else is
   touched.

3. Run SedArch from `SedArch_v1/SedArch_Python_GUI_v1` as before.

A run file that uses none of the new options gives the same results as v1.

### Without apply_v2.sh

The script only copies files, so you can do the same by hand.

First check that `SedArch_v1` is at the base commit:

```bash
git -C SedArch_v1 rev-parse --short HEAD
```

It should print `51cef30`. On a later v1 commit, v2 files may replace newer v1
files; run `git -C SedArch_v1 checkout 51cef30` to match the base exactly.

Then copy the contents of `SedArch_v2/SedArch_Python_GUI_v1/` over
`SedArch_v1/SedArch_Python_GUI_v1/`, keeping the folder structure and
replacing files that already exist:

- macOS or Linux:

  ```bash
  cp -R SedArch_v2/SedArch_Python_GUI_v1/. SedArch_v1/SedArch_Python_GUI_v1/
  ```

- Windows (Command Prompt):

  ```bat
  xcopy SedArch_v2\SedArch_Python_GUI_v1 SedArch_v1\SedArch_Python_GUI_v1 /E /Y
  ```

- Or with a file manager: open both folders and drag the contents of the v2
  folder onto the v1 folder, choosing to replace existing files.

## What is new

| Path | Content |
|---|---|
| `sedarch/landformDynamics/` | rivers routed on the surface, stream-power incision, offshore spreading, creep |
| `sedarch/highEnergyEvents/` | floods, tsunami and storm sand sheets, boulders, preservation |
| `sedarch/paleoEnvironment/` | environment fields, classes, producers, aeolian transport |
| `sedarch/carbonatePlatform/` | carbonate factories, cellular automaton, transport, statistics, synthetic seismic |
| `sedarch/processes/` | fuzzy growth rules, wave fronts, wave drift, horizontal motion, optional wave base for dispersion |
| `sedarch/model/`, `io/`, `config.py` | wiring for the new tables and result maps, sections |
| `validation/` | benchmarks for each module and the regression script `compare.py` |
| `docs/` | user manual, file formats, engine steps, roadmaps |
| `examples/61_…` to `examples/109_…` | new examples, with `make_examples.py`, `check_examples.py` and `README.md` |
| `case_studies/` | Ding 2019 margin, Gulf of Lions 500 ka wave base, Congo fan, Madagascar reef, Sendai plain, Thailand preservation |

## Result files

Large results (`result.gridb`, checkpoints, NetCDF) and run logs are not
stored. Run an example or case again to write them:

```bash
cd SedArch_v1/SedArch_Python_GUI_v1
python -m sedarch examples/61_upland_river_margin/run.toml
```

## Adding changes

Copy each new or changed file to the same path under `SedArch_Python_GUI_v1/`
here, add new paths to `FILES.txt`, then commit. If you work in a SedArch_v1
git checkout with v2 applied, `sync_from_v1.sh SedArch_v1` does the copying.
