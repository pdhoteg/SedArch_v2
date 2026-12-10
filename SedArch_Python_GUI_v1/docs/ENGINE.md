# SedArch engine (`sedarch/`)

The `sedarch` package is the SedArch simulation engine. File formats are in
[FILE_FORMATS.md](FILE_FORMATS.md).

## Running

```bash
python -m sedarch examples/08_ooid_ramp/run.toml             # one run
python -m sedarch stage_1.toml stage_2.toml                  # runs in turn
python -m sedarch run.toml --set "tide.range=6"              # a value changed
python -m sedarch run.toml --measures measures.toml          # measures.csv at the end
python -m sedarch --ensemble ensemble.toml                   # ensemble or calibration
```

Relative paths in a run file (maps, curves, `output`) are taken from the
current folder, so the examples are run from the project folder
(`examples/<name>/...`). With the environment variable `SEDARCH_RUN_RELATIVE` set, they
are taken from the run file's folder instead. The log goes to stderr.

From Python:

```python
from sedarch.model.simulation import Simulation

def on_step(step, total, time, top, sealevel):
    print(step, total, time, top.shape, sealevel)
    return False            # True stops the run after this step

sim = Simulation("examples/08_ooid_ramp/run.toml", step_callback=on_step,
                 settings=["tide.range=6"],          # as --set
                 measure_file="measures.toml")       # as --measures
# restart="examples/55_gulf_rift_checkpoints/output/result_30.ckpt"
# goes on from a checkpoint, as --restart
sim.run()                   # False when the run file or initial state is wrong
sim.ok, sim.cancelled, sim.output
sim.cfg                     # the run settings (sedarch.config.RunConfig)
sim.state                   # the model state (sedarch.model.state.ModelState)
```

`step_callback` is called after each step is written; `top` is a copy of the
surface, shape `(nx, ny)`. The callback does not change the output.

## Package layout

| Module | Contents |
|---|---|
| `cli.py`, `__main__.py` | command line |
| `config.py` | run file (TOML) read into typed settings: `RunConfig`, one settings class per process group; `apply_setting` (`--set`) |
| `numerics.py` | number types (`REAL`, `COMPLEX`, `FILE_FLOAT`), precision switch, elementary functions, rounding |
| `errors.py` | `InputError` |
| **model/** | |
| `model/simulation.py` | `Simulation`: settings, initial state, step loop, output of the steps, postprocess |
| `model/state.py` | `ModelState` (surface, columns, tectonics, process maps); initial state of a new or continued run (carried maps, horizon shifts and offsets); output header |
| `model/processes.py` | the transport processes in their order (`ChannelRefill`, `Waves`, `WaveCurrents`, `Dispersion`, `ChannelFlow`, `SheetFlow`, `Tides`, `Hillslope`, `StreamPower`, `Growth`, `Pelagic`, `SlopeFailure`, `Karst`, `Cementation`, `Organic`), `make_transport` |
| `model/structure.py` | `Structure`: tectonics, faults (lateral motion, folding of buried layers, thrust stacking and `FAULT_BURIED`), salt flow, thermal subsidence, flexure; `[structure]` order and sub-steps |
| `model/measures.py` | `[[measure]]` tables, their values at the end of a run, `measures.csv` |
| `model/ensemble.py` | `--ensemble`: designs (Latin hypercube, grid, Morris, list), members run as `python -m sedarch` processes, sensitivity (Morris, Spearman), Nelder–Mead calibration |
| `model/synthetic.py` | `[synthetic]`: rock physics of the final columns, synthetic seismic traces and well logs |
| `model/facies.py` | `[[facies]]`: the class of the deposit of every step (`FACIES`), net-to-gross and the net bodies (union of touching net layers) after the last step |
| `model/checkpoint.py` | `[checkpoint]` and `--restart`: checkpoint file (header, hashes of the result written so far and of the state), the state saved as a pickle read back only with sedarch, numpy and plain Python types |
| `model/stability.py` | `Stability`: the increments, diffusion numbers and caps of every explicit scheme (`[stability]`), the table and warnings at the end of the log |
| `model/provenance.py` | `[provenance]`: names of the sources, per-sediment settings turned into per-copy settings, `PROV_<NAME>` maps and source volumes |
| `model/sequence.py` | `[sequence]`: the sea (water joined to the grid edge), land area and shoreline length (marching squares) in every step, the move and relative sea-level change, the systems tract and key surface; `ACCOMMODATION`, `A_TO_S`, `SYSTEMS_TRACT`; `sequence.csv` and the table in the log |
| `model/horizons.py` | `Horizons`: written surfaces lowered by compaction, folded with the buried layers and moved with the columns; `HORIZON_SHIFT`, `HORIZON_DX`, `HORIZON_DY` |
| **io/** | |
| `io/toml.py` | small TOML reader |
| `io/grid_file.py` | `.grid` / `.gridb` map files |
| `io/result_file.py` | the layers of a result (for `continue_from`) |
| `io/grid_reader.py` | reader of result text (`KEY = value`) |
| `io/grid_data.py` | rank and conversion of read values |
| `io/grid_writer.py` | `.grid` text output (`.gridb` through `gridb.py`) |
| `io/gridb.py` | binary results; `gridb_to_text` |
| `io/surface_names.py` | `BATHYMETRY`, `SURFACE_<time>` |
| `io/surface_import.py` | bathymetry, horizons and fault traces from interpretation files in world coordinates: scattered points, IRAP grids, fault sticks and trace tables |
| `io/result_export.py` | `export` of a result: ParaView (`.pvd`, `.vts`), NetCDF (`.nc`), Eclipse corner-point grid (`.grdecl`), ZMAP+ and CPS-3 horizon grids, `.csv` and `.xyz` tables |
| `io/seismic_files.py` | SEG-Y and LAS writers |
| `io/numbers.py` | reading numbers, `%g` output |
| **core/** | |
| `core/sediment_column.py` | `SedColumn`: layers of sediment thicknesses, erosion, deposition; with provenance each grain class as one copy per source (groups) |
| `core/column_grid.py` | `ColumnGrid`: one column per node |
| `core/grid_ops.py` | interpolation, curves, slopes, grid rotation |
| `core/geometry.py` | points (complex numbers) in grid units |
| `core/triangulation.py` | Delaunay triangulation (exact integer geometry) |
| **processes/** | |
| `processes/base.py` | `Process` interface, `StepTime` (times of a step or sub-step) |
| `processes/waves.py` | wave energy: refraction, dissipation, vectors |
| `processes/dispersion.py` | slope and wave dispersion (diffusion) |
| `processes/channels.py` | channel erosion, deposition, rework, refill |
| `processes/channel_paths.py` | down-slope paths, shifting, avulsion, resampling, profiles |
| `processes/basins.py` | sub-basin detection and filling |
| `processes/growth.py` | in-situ growth (carbonates, aggradation), water clarity (turbidity) |
| `processes/wave_currents.py` | wave-induced (longshore) currents |
| `processes/sheet_flow.py` | sheet flow and stream-power erosion (overland flow routing, orographic rain) |
| `processes/tides.py` | tides: currents from the tidal prism (priority flood), erosion, settling of the load |
| `processes/hillslope.py` | hillslope diffusion of the land (linear or non-linear creep) |
| `processes/pelagic.py` | pelagic and hemipelagic rain, carbonate dissolution below the lysocline and CCD |
| `processes/slope_failure.py` | slope failure: slumps, debris flows and turbidity currents |
| `processes/karst.py` | subaerial exposure and karst dissolution |
| `processes/cementation.py` | early marine and meteoric cementation; cemented part of each step's deposit |
| `processes/organic.py` | organic matter: bottom-water oxygen and the TOC of the deposit |
| `processes/bedrock.py` | bedrock units: the unit at the top of the rock, its erodibility and the sediment it sheds |
| `processes/salt.py` | salt flow: a viscous salt layer under the model (withdrawal minibasins, diapirs) |
| `processes/backstrip.py` | backstripping after the run: decompacted thickness and tectonic subsidence |
| `processes/compaction.py` | mechanical compaction of the columns and horizons |
| `processes/tectonics.py` | vertical tectonics |
| `processes/faults.py` | kinematic faults: profiles, linkage, tip propagation, lateral motion, thrust sequences, stacking, displacement at depth |
| `processes/isostasy.py` | flexural isostasy and thermal subsidence |
| `processes/_dispersion_nb.py`, `_channels_nb.py` | dispersion increments and channel profiles compiled with numba (used when numba is installed) |

## The step loop

`Simulation.run()` reads the run file into a `RunConfig`, builds the
initial state (writing the output header and the initial layers:
`BATHYMETRY` and the basement `SED1..n`, or the layers of the
`continue_from` result), builds the transport processes (checking their
settings), the structure and the horizons, and runs `step_count` steps. A
process runs when one of its groups has a factor that is not zero (waves:
when it has groups). Each step:

1. adds an empty layer to every column;
2. runs the transport processes over the step, or over each sub-step: with
   `[[bedrock_unit]]` the unit at the top of the rock is found first
   (`BEDROCK_UNIT_MAP`; it sets the erodibility of the bare rock and the
   composition of the basement layer), then every process is prepared (growth: the sediment not grown, for the turbidity),
   then they run in turn:
   1. high-energy events (tsunami and storm sand sheets from the
      shoreface, inland floods; `HEE_DEPOSIT`, `HEE_EROSION`,
      `HEE_FLOW_DEPTH`, `HEE_SPEED`);
   2. channel refill (the load reworked in the previous step is put back);
   3. waves: energy map and vectors (`WAVE_ERG_MAP`, `WAVE_ERGVX_MAP`,
      `WAVE_ERGVY_MAP`), then dispersion by waves;
   4. wave currents (`WAVE_CUR_VX_MAP`, `WAVE_CUR_VY_MAP`);
   5. dispersion;
   6. channel flow (and sub-basin filling where a path ends in a basin),
      rework;
   7. sheet flow (`SFLOW_DISCHARGE_MAP`, `SFLOW_DEPTH_MAP`);
   8. tides (`TIDE_VELOCITY_MAP`);
   9. hillslope diffusion;
   10. stream power (with orographic rain), or instead landform dynamics
      (rivers, offshore spreading and creep; `LD_DISCHARGE`,
      `LD_EROSION`, `LD_DEPOSITION`);
   11. growth (`TURBIDITY_MAP` with a clarity curve);
   12. pelagic rain (`PELAGIC_MAP`);
   13. slope failure (`SLOPE_FAILURE_MAP`);
   14. karst (`EXPOSURE_MAP`, `KARST_MAP`);
   15. cementation (`CEMENT_MAP`);
   16. organic matter (`TOC_MAP`, `OXYGEN_MAP`; the TOC of what the step
       laid down);
3. with `[structure]` order `"start"` or several sub-steps, the structure
   moves before (start) or after (end) the transport of each sub-step, and
   the surface is raised at once; faults with lateral motion move the
   columns and the horizons by whole cells;
4. compaction, lowering the surfaces written earlier;
5. by default, the structure moves once: tectonics, faults (the thrust
   sequence chooses the fault that slips; with `fold_layers` the buried
   layers and the horizons fold; with `stack_thrusts` the footwall columns
   a sheet covers are summed in `FAULT_BURIED`), salt flow
   (`SALT_THICKNESS`, `SALT_ROOF`), thermal subsidence, flexure;
6. writes `TIME`, `SEALEVEL`, `SURFACE_<time>` (without the tectonics),
   `SED1..n` and the maps of the step, `TECTONICS`, `FAULT_THROW`,
   `FAULT_BURIED`, `FLEX_DEFLECTION`, `THERMAL_SUBS` and, with `[maps]
   erosion = true`, `EROSION` (what the transport took off the surface in
   the step) and `EXHUMATION` (its sum since the start);
   with `[budget]`, before the step is written, the rows of the step go to
   `budget.csv`: after every process the volume of each grain class above
   the basement is summed (`class_inventory`) and its change added to the
   row of the process; with `[sequence]`, the shoreline, tract and key
   surface of the step are found from the surface at the start and the
   end of the step, and `ACCOMMODATION`, `A_TO_S` and `SYSTEMS_TRACT` are
   written after `FACIES`;
7. with `[checkpoint]`, writes the checkpoint of the step when it is due
   (`<result>_<step>.ckpt`); with `[stability]` on_limit = "stop", ends
   the run when a cap of increments or passes cut a call short.

A restart (`--restart file.ckpt`) builds the set-up from the run file as a
new run does, checks that the run file and the result written so far are
those of the checkpoint, cuts the result file back to them, loads the
state and runs on from the next step.

After the last step the horizon volumes are written (with compaction,
lateral motion or folding of buried layers), then, with `[backstrip]`,
`BACKSTRIP_THICKNESS` and `BACKSTRIP_SUBSIDENCE` and, with `[cementation]`,
`CEMENT_FRACTION` (from the number of layers of each column kept at the end
of every step); the log shows the volume by
which each process raised and lowered the surface and, with `[provenance]`,
the volume of each source in the deposit, with `[[facies]]`,
`NET_TO_GROSS`, `NET_THICKNESS`, `CONNECTED_FRACTION` and `NET_BODY` are
written and the log shows the volume of each facies and the net bodies,
with `[budget]` the log shows the run totals of each grain class by process, with
`[sequence]` the table of the tracts and key surfaces,
the log ends with the stability table of the explicit schemes, the measures
(`--measures`, `measures.csv`) and the synthetic seismic and wells
(`[synthetic]`, `.sgy` and `.las` beside the result) are written, the result
is exported (`export`: `.pvd`, `.nc`, `.grdecl`, ...), and the
`postprocess` command, if any, is run.

A new transport process is a `Process` subclass in `model/processes.py`
(`describe`, `prepare`, `run`) with its numerical work in `processes/`, a
settings class and table in `config.py`, and an entry in
`make_transport`.

## Data

- Grids are `numpy` arrays of `numerics.REAL` of shape `(nx, ny)`, indexed `[ix, iy]`
  (files hold `ny` rows, south first, of `nx` values).
- Curves are `numerics.COMPLEX` arrays (`x + 1j*y`).
- Tables (sources, …) are `(nparams, nsrc)` arrays.
- Nodes are `(ix, iy)` tuples; node sets are visited in `(iy, ix)` order and
  distance lists are sorted by `(d², iy, ix)`.

## Precision

- The engine computes in double precision (`numerics.REAL` = float64,
  `COMPLEX` = complex128) with numpy's vectorised functions. Result and map
  files store 32-bit floats (`numerics.FILE_FLOAT`): values are rounded when
  written, and a `continue_from` run starts from the rounded values.
- With `SEDARCH_PRECISION=32` in the environment (read when `sedarch` is
  imported) the engine computes in single precision: every value is
  float32, mixed expressions are computed in double and rounded to float32,
  and sin, cos, exp, tanh and atan2 are computed by the `math` module
  element by element. Single precision gives the same file bit for bit on
  every machine and reproduces the samples in `output/`;
  `validation/compare.py` uses it. `validation/compare.py --double` runs the
  samples in double precision and measures the differences.
- Channels, basins and faults choose paths and cells by comparing levels,
  so the two precisions can route a channel or place a lobe differently:
  local thicknesses differ, the deposited volume does not.

## Reproducible results

- Operations run in a fixed order, in both precisions.
- Division by zero gives IEEE inf/nan (`np.divide` under `np.errstate`).
- Node sets are visited in `(iy, ix)` order and distance lists are sorted by
  `(d², iy, ix)`.
- The channel path shift counter (`channel_paths._shift_icall`) runs on
  across the runs of one command; the GUI resets it before each run.
- The numba code keeps the order of operations of the Python code (every
  operand of the engine's float type), so results are the same with and
  without numba.
- In numba code a value is taken to double with `np.float64(x)`, not
  `float(x)`: numba keeps `float()` of a float32 as float32, so
  `float(a) * float(b)` would be computed in single precision.
