# SedArch v2

SedArch is a set of programs for sedimentary and stratigraphic forward modelling:
simulating sediment transport, carbonate growth, sea-level change, tectonics, waves and
fluvial processes over geological time, and looking at the results.

This repository is complete: it needs no other SedArch repository.

| Folder | What it is |
|---|---|
| [`SedArch_Python_GUI_v2/`](SedArch_Python_GUI_v2) | the SedArch simulation engine (Python) and its desktop GUI (PySide6): run files, runner, viewer, run comparison |
| [`SedArchPostPro_v1/`](SedArchPostPro_v1) | SedArchPostPro: 4D viewer and post-processing tools for SedArch models (PySide6, OpenGL): present-day depth, rock properties, wells, sub-models, average maps, regridding, Monte Carlo statistics, and export to ParaView, NetCDF and GPM HDF5 |
| [`SedArch_Paleobathymetry/`](SedArch_Paleobathymetry) | paleobathymetry by 3D backstripping, with a browser GUI: restores present-day horizons to their paleo water depth and writes start surfaces for SedArch runs |

## Quick start

With Python 3 and git installed:

```bash
git clone https://github.com/pdhoteg/SedArch_v2.git
cd SedArch_v2/SedArch_Python_GUI_v2
pip install -r requirements.txt
python -m sedarch examples/04_birdsfoot_lobes/run.toml
python sedarch_gui.py
```

See the README of each folder for installation and use, and
[`docs/USER_MANUAL.md`](SedArch_Python_GUI_v2/docs/USER_MANUAL.md) for the user manual.

## What is new since SedArch_v1

| Path in `SedArch_Python_GUI_v2/` | Content |
|---|---|
| `sedarch/carbonatePlatform/` | carbonate factories, cellular automaton, transport, statistics, synthetic seismic |
| `sedarch/landformDynamics/` | rivers routed on the surface, stream-power incision, offshore spreading, creep |
| `sedarch/highEnergyEvents/` | floods, tsunami and storm sand sheets, boulders, preservation |
| `sedarch/paleoEnvironment/` | environment fields, classes, producers, aeolian transport |
| `sedarch/processes/` | fuzzy growth rules, wave power, wave fronts with breaking of irregular waves, sediment moved by waves, wave drift, horizontal motion, optional wave base for dispersion |
| `validation/` | benchmarks for each module and the regression script `compare.py` |
| `examples/61_...` to `examples/111_...` | new examples |
| `case_studies/` | new case studies, from the Gulf of Lions to the Sendai plain |

A run file that uses none of the new options gives the same results as v1.

[SedArch_v1](https://github.com/pdhoteg/SedArch_v1), the version described in the SedArch
paper (2027), is archived and stays unchanged. Before version 2.0.0 this repository held
only the files that differed from it.

## License

GNU General Public License v3.0 - see [LICENSE](LICENSE).
