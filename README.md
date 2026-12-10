# SedArch v2

SedArch v2 adds a **landform dynamics** module to the Python SedArch
(`SedArch_Python_GUI_v1` in the SedArch_v1 repository): rivers routed on the
surface, valleys cut by stream power, the river load spread down the sea floor,
and creep on land and sea floor, with a grain budget.

This repository holds **only the files that are new or changed** with respect to
SedArch_v1, so it stays small. It is applied on top of a SedArch_v1 checkout.

| | |
|---|---|
| Base | SedArch_v1, commit `51cef30` |
| Layout | the same paths as `SedArch_Python_GUI_v1/` in SedArch_v1 |
| List of files | `FILES.txt` |

## Using v2 with v1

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
   files are replaced by full copies; new files are added. Nothing else in v1
   is touched. To return to plain v1, run `git checkout . && git clean -fd`
   inside `SedArch_v1/SedArch_Python_GUI_v1` (this also removes any of your own
   uncommitted files there).

3. Run SedArch as before, from `SedArch_v1/SedArch_Python_GUI_v1`.

Without `[landformDynamics]` in a run file nothing changes: all 60 v1 examples
give byte-identical results with v2 applied.

## What is new

| Path | Content |
|---|---|
| `sedarch/landformDynamics/` | the module: settings, flow routing, rivers, offshore spreading, creep |
| `sedarch/config.py`, `io/toml.py`, `model/state.py`, `model/simulation.py`, `model/processes.py` | wiring: the `[landformDynamics]` table, dotted table names, the `LD_DISCHARGE`, `LD_EROSION`, `LD_DEPOSITION` result maps |
| `validation/landform_benchmarks.py` | analytic tests: river profiles, creep, mass balance |
| `docs/` | user manual, file formats (section 4u), engine steps, `LANDFORM_DYNAMICS_ROADMAP.md` |
| `examples/61_upland_river_margin/` | new example; `make_examples.py`, `check_examples.py`, `README.md` updated |
| `case_studies/ding2019_margin/` | the passive-margin case of Ding et al. (2019, Geosci. Model Dev.) and its comparison with the paper; an interim validation benchmark, to be replaced by SedArch's own cases once the module is final; see its `NOTE.md` |

## Result files

Large results are not stored. Recreate them with:

```bash
cd SedArch_v1/SedArch_Python_GUI_v1
python -m sedarch examples/61_upland_river_margin/run.toml
python -m sedarch case_studies/ding2019_margin/REF/run.toml
python case_studies/ding2019_margin/compare_case.py REF
```

The Ding maps in `case_studies/ding2019_margin/maps/` are resampled from the
authors' published input files (GMD-models repository); `make_case.py` rebuilds
them from a clone of that repository.

## Keeping v2 up to date

Work in a v1 checkout with v2 applied, then copy every file that differs from
the v1 base into this repository:

```bash
SedArch_v2/sync_from_v1.sh SedArch_v1
```

The script copies the files listed in `FILES.txt` plus any tracked v1 file
changed since the base commit, and adds new names to `FILES.txt`. New files
(not tracked in v1) must be added to `FILES.txt` by hand first.
