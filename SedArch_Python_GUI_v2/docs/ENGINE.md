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
python -m sedarch --check-step run.toml                      # error of the step
python -m sedarch --check-step --check-shake 0.1 run.toml    # shaken by 10 cm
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
| `numerics.py` | number types (`REAL`, `COMPLEX`, `FILE_FLOAT`), elementary functions, rounding |
| `errors.py` | `InputError` |
| **model/** | |
| `model/simulation.py` | `Simulation`: settings, initial state, step loop (sub-steps, the balance after each process), output of the steps, postprocess |
| `model/loop.py` | the times of the steps and sub-steps (eqs. 2 and 3), the exact mean of the sea-level curve over a (sub-)step (eq. 5), `Balance` and `BalanceError` (eqs. 1 and 6 after each process), `Volumes` that a process reports |
| `model/start.py` | the starting state of a new or continued run (carried maps, horizon shifts and offsets), the header of the result file; the shaken start of the check run |
| `model/check_step.py` | `--check-step`: the run three times (as given, twice the sub-steps, a shaken start) and the differences |
| `model/state.py` | `ModelState` (surface, columns, tectonics, process maps); the writing of a starting layer |
| `model/processes.py` | the transport processes in their order (`Waves`, `WaveCurrents`, `Dispersion`, `Rivers`, `TurbidityCurrents`, `SheetFlow`, `Tides`, `Hillslope`, `StreamPower`, `Growth`, `Pelagic`, `SlopeFailure`, `Karst`, `Cementation`, `Organic`), `make_transport` |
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
| `io/records.py` | the contents of map and result files, text or binary, as records: a keyword with a number, a list, a map, a stack of maps or text |
| `io/text_grid.py` | the text format (`.grid`): reading and writing |
| `io/grid_file.py` | `.grid` / `.gridb` map files |
| `io/result_file.py` | the layers of a result (for `continue_from`); `EndCheck`: whether the file was cut off |
| `io/gridb.py` | binary results; `gridb_to_text` |
| `io/surface_names.py` | `BATHYMETRY`, `SURFACE_<time>` |
| `io/surface_import.py` | bathymetry, horizons and fault traces from interpretation files in world coordinates: scattered points, IRAP grids, fault sticks and trace tables |
| `io/result_export.py` | `export` of a result: ParaView (`.pvd`, `.vts`), NetCDF (`.nc`), Eclipse corner-point grid (`.grdecl`), ZMAP+ and CPS-3 horizon grids, `.csv` and `.xyz` tables |
| `io/seismic_files.py` | SEG-Y and LAS writers |
| `io/numbers.py` | reading numbers, `%g` output |
| **core/** | |
| `core/strata.py` | `Strata`: the sediment layers of all columns, one layer per step, on a basement that never runs out; bulk erosion and deposition |
| `core/exchange.py` | exchange between bed and flow: mixing layer, selective erosion and deposition (FILE_FORMATS 4z3) |
| `core/curves.py` | `Curve`: a factor or level against time, elevation and so on, linear between the points |
| `core/triangulation.py` | Delaunay triangulation (exact integer geometry) |
| **processes/** | |
| `processes/base.py` | `Process` interface, `StepTime` (times of a step or sub-step) |
| `processes/wave_power.py` | waves (`[[wave]]`) as they are without other settings, `transport = "average"`: friction and breaking of the waves, sediment carried down the slope (Bailard 1981); bare rock worn at most at E = k V² (eq. 9; `[sediments] rock_wear`, ASSUMED, from Trenhaile and Layzell 1980) unless `[sediments] loose_basement = true`; sub-steps limited by the change of each cell (`CHANGE`, 16 × S) and by its outflow (`THROUGH`, 64 × S, ASSUMED, numerical; test 10 compares it with 16 × S within 5 cm, ASSUMED, after 2 to 3.5 cm were measured; whole runs with different limits can end metres apart, so "average" results are not reproducible to centimetres across limits); a sub-step whose laid bed stands out from its surroundings by more than S (`STAND_OUT`, ASSUMED) or changes by more than 16 × S is taken again with half the time, and the run stops after `MOST_HALVINGS` (test 11) (FILE_FORMATS 4z5; tests: `validation/wave_power_benchmarks.py`; the rock law, eq. 9: `validation/rock_wear_benchmarks.py`) |
| `processes/wave_fronts.py` | waves with `[wave_fronts]` `transport = "shoreface"`: way to the shore, breaking, friction, energy and height (FILE_FORMATS 4z5; tests: `validation/wave_front_benchmarks.py`) |
| `processes/wave_shoreface.py` | sediment moved by these waves, size by size, implicit (FILE_FORMATS 4z5; tests: `validation/wave_shoreface_benchmarks.py`) |
| `processes/wave_strip.py` | sea floor outside the open edges of the grid, for the sediment moved by waves (FILE_FORMATS 4z5, Grid edges) |
| `processes/wave_drift.py` | onshore drift (`[wave_fronts]` `onshore_efficiency`) and the threshold of motion under waves |
| `processes/slope_diffusion.py` | slope dispersion (`[[dispersion]]`): diffusion of several grain sizes that keeps the mass of each, implicit (FILE_FORMATS 4z4; tests: `validation/slope_diffusion_benchmarks.py`) |
| `processes/wave_base.py` | wave base of `[[dispersion]]`: erosion above it, no deposit there (tests: `validation/wave_base_benchmarks.py`) |
| `processes/rivers.py` | rivers of `[[channel]]` groups without turbidity events: size of the river, flood share (`flood_share` or `FLOOD_SHARE`, never from the sediment supply), implicit bed (eq. 5) on the sediment layers, course and change of course, sub-steps (FILE_FORMATS 4z6; tests: `validation/river_benchmarks.py`) |
| `processes/lakes.py` | priority flood (Barnes et al. 2014), lake levels and outlets, settling of the load in standing water (eq. 6), the cells of a closed basin and its sill |
| `processes/bends.py` | bends of the river course (`bank_migration`): centre line, eq. 7 of Howard and Knutson (1984), neck cutoffs; its banks slowed by height, rock and mud (`Ground`, `Layers`); the old bed of a loop cut off (`loop_cover`) |
| `processes/turbidity.py` | turbidity currents (`[[channel]]` with `event_period` and `event_duration`): the four-equation model of Parker et al. (1986) down a path, entrainment of Garcia and Parker (1993) for sand and of Partheniades (1965) for mud, settling mud taken up again while it is loose, the deposit and the erosion on the sediment layers; thickness limited by the water depth, run-up on rising ground; slow (subcritical) currents solved from downstream, spill over banks as currents of their own, clouds in closed basins and their overflow (FILE_FORMATS 4z7; tests: `validation/turbidity_benchmarks.py`) |
| `processes/in_place_growth.py` | growth in place (`[[growth]]`, stage 6): laws of depth (eq. 1 of Bosscher and Schlager 1992 as a table, level curves, fuzzy rules), the exact piecewise solution of the surface under a moving sea (no sub-steps; step doubling of pieces with a changing time curve), muddy water (eq. 4, conjugate gradients); the layers go into the Strata (FILE_FORMATS 4m; tests: `validation/growth_benchmarks.py`) |
| `processes/wave_currents.py` | longshore current and sand drift of breaking waves (Longuet-Higgins 1970; CERC 1984): Godunov fluxes at the faces of the cells, implicit sub-steps, sand carried cell after cell through the mixing layer, what comes in over the edges (FILE_FORMATS 4z5b; tests: `validation/longshore_benchmarks.py`) |
| `processes/sheet_flow.py` | sheet flow and stream-power erosion (overland flow routing, orographic rain) |
| `processes/tides.py` | tides: currents from the tidal prism (friction balance), erosion, dispersion along the current and settling of the load, multigrid solver |
| `processes/hillslope.py` | hillslope diffusion of the land (linear or non-linear creep) |
| `processes/pelagic.py` | pelagic and hemipelagic rain, carbonate dissolution below the lysocline and CCD |
| `processes/slope_failure.py` | slope failure: slumps, debris flows and turbidity currents (FILE_FORMATS 4e; tests: `validation/slope_failure_benchmarks.py`) |
| `processes/karst.py` | subaerial exposure and karst dissolution |
| `processes/cementation.py` | early marine and meteoric cementation; cemented part of each step's deposit |
| `processes/organic.py` | organic matter: bottom-water oxygen and the TOC of the deposit |
| `processes/bedrock.py` | bedrock units: the unit at the top of the rock, its erodibility and the sediment it sheds |
| `processes/salt.py` | salt flow: a viscous salt layer under the model (withdrawal minibasins, diapirs) |
| `processes/backstrip.py` | backstripping after the run: decompacted thickness and tectonic subsidence |
| `processes/compaction.py` | mechanical compaction of the columns and horizons |
| `processes/uplift.py` | vertical uplift and subsidence (`[[tectonics]]`, stage 6): factor × map × the exact integral of the time curve over the (sub-)step (eq. 5) |
| `processes/faults.py` | kinematic faults: profiles, linkage, tip propagation, lateral motion, thrust sequences, stacking, displacement at depth |
| `processes/isostasy.py` | flexural isostasy and thermal subsidence |

## The step loop

`Simulation.run()` reads the run file into a `RunConfig`, builds the
initial state (writing the output header and the initial layers:
`BATHYMETRY` and the basement `SED1..n`, or the layers of the
`continue_from` result), builds the transport processes (checking their
settings), the structure and the horizons, and runs `step_count` steps. A
process runs when one of its groups has a factor (dispersion:
`diffusivity`) that is not zero (waves: when it has groups). Each step n (from 0) runs from t_n = t0 + n·Δt to t_(n+1), both worked
out anew in double precision (eq. 2: no sum of steps, so 4000 steps of
0.1 ka from −23 030 ka end at −22 630 ka exactly), and is cut into the
`[time] substeps` N sub-steps from t_(n,j) = t0 + (n + j/N)·Δt
(`model/loop.py`, eq. 3). The processes act as operators: each gets the
(sub-)step (`StepTime`: begin, duration, end, limit) and the state,
changes the state over it with the sea level the exact mean of the
curve over the (sub-)step (eq. 5), and
keeps nothing between runs but its own totals. The order is fixed
(splitting of first order, eq. 4). Each step:

1. with `[sequence]`, notes the surface and the layers at its start;
   adds an empty layer to every column;
2. in each sub-step, runs the transport processes (structure before
   them with `order = "start"`, after them with `"end"` when it is split): with
   `[[bedrock_unit]]` the unit at the top of the rock is found first
   (`BEDROCK_UNIT_MAP`; it sets the erodibility of the bare rock and the
   composition of the basement), then every process is prepared (growth: the sediment not grown, for the turbidity),
   then they run in turn:
   1. high-energy events (tsunami and storm sand sheets from the
      shoreface, inland floods; `HEE_DEPOSIT`, `HEE_EROSION`,
      `HEE_FLOW_DEPTH`, `HEE_SPEED`);
   2. waves: the power they spend on the bed, once (`WAVE_ERG_MAP`,
      `WAVE_ERGVX_MAP`, `WAVE_ERGVY_MAP`, `WAVE_HEIGHT`; with a
      `bed_speed_curve` in `[[growth]]` also `WAVE_BED_SPEED`), and the
      spreading of the sediment they keep in motion. With `transport = "shoreface"`
      they are computed again whenever the bed has changed by `max_change`;
      the maps are those over the new bed, and the onshore drift follows;
   3. wave currents (`WAVE_CUR_VX_MAP`, `WAVE_CUR_VY_MAP`);
   4. slope dispersion (`slope_diffusion.py`, on the sediment layers
      themselves), then the wave base of its groups;
   5. rivers (`rivers.py`: each source in turn, in an order that changes
      from step to step, in parts of the step), then the turbidity currents
      (`turbidity.py`: the events of the step, each source in turn);
   6. sheet flow (`SFLOW_DISCHARGE_MAP`, `SFLOW_DEPTH_MAP`);
   7. tides (`TIDE_VELOCITY_MAP`);
   8. hillslope diffusion;
   9. stream power (with orographic rain), or instead landform dynamics
      (rivers, offshore spreading and creep; `LD_DISCHARGE`,
      `LD_EROSION`, `LD_DEPOSITION`);
   10. growth (`in_place_growth.py`: exact, no sub-steps; `TURBIDITY_MAP`
       with a clarity curve or a fuzzy rule on `clastic_rate`);
   11. pelagic rain (`PELAGIC_MAP`);
   12. slope failure (`SLOPE_FAILURE_MAP`);
   13. karst (`EXPOSURE_MAP`, `KARST_MAP`);
   14. cementation (`CEMENT_MAP`);
   15. organic matter (`TOC_MAP`, `OXYGEN_MAP`; the TOC of what the step
       laid down);

   after each process `Balance.after` checks eq. 1 (the top of the rock,
   z − deposit, may rise only under structure: by more than 1e-6 m,
   ASSUMED, the run stops) and, for a process that reports what it took
   in and gave out (`volumes()`), eq. 6: the change of the volume of the
   sediment equals in − out plus the rock worn, within 1e-9 of the volume
   moved and 1e-9 m over the grid (ASSUMED). It is tested for each
   sediment where the process reports its volumes for each (rivers,
   growth, hillslope, sheet flow, stream power, waves, wave currents, slope
   dispersion and turbidity currents; the worn bedrock enters with the fractions of the
   basement), else on the sum of the sediments, and the log says which.
   The solid of each sediment of every column is summed once after each
   process (on several threads for a large grid); structure that only
   moves columns moves those sums with them. These passes cost time in
   small grids with many layers (some 11 % of the run of example 88,
   160 x 20 nodes and 400 layers; within the noise of the timing in
   example 34); on 23 December the author decided to keep eq. 6 after
   every process all the same, and `[testing] no_balance` leaves them out
   only to time the rest of the loop (test 15). The layer store gets room for the starting layers only and then
   grows by 16 layers at a time, as before stage 7: its layout changes the
   rounding of sums over the layers (some 1e-18 m), which rivers and waves
   can grow into different results (example 22). A break raises `BalanceError`
   with the process, the time and the amount; the run stops and the
   result file keeps the steps before. The carbonate
   platform and landform dynamics
   do not report their volumes: their change is recorded only (eq. 1 is
   still checked after them);
3. with `[structure]` order `"start"` or several sub-steps, the structure
   moves before (start) or after (end) the transport of each sub-step, and
   the surface is raised at once; faults with lateral motion move the
   columns and the horizons by whole cells;
4. compaction, lowering the surfaces written earlier (once a step);
5. by default, the structure moves once: tectonics, faults (the thrust
   sequence chooses the fault that slips; with `fold_layers` the buried
   layers and the horizons fold; with `stack_thrusts` the footwall columns
   a sheet covers are summed in `FAULT_BURIED`), salt flow
   (`SALT_THICKNESS`, `SALT_ROOF`), thermal subsidence, flexure;
6. writes `TIME` (t_(n+1)), `SEALEVEL` (the curve at t_(n+1)), `SURFACE_<time>` (without the tectonics),
   `SED1..n` and the maps of the step, `TECTONICS`, `FAULT_THROW`,
   `FAULT_BURIED`, `FLEX_DEFLECTION`, `THERMAL_SUBS` and, with `[maps]
   erosion = true`, `EROSION` (what the transport took off the surface in
   the step) and `EXHUMATION` (its sum since the start); the records of
   the layer are gathered first, and before the first layer of the run
   every map of it that the starting layer lacks is added there as 0 (no
   value yet; section 2.7 of the stage 7 specification: every map from the
   first layer on). The writer is watched from the start of the run to
   that point, so the maps the processes wrote into the starting layer
   themselves count. The parts of the sources (`PROV_*`) are of the
   deposit and are not added;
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

The log ends with the balance of each process over the run: the change
of the volume of sediment, what it reported in and out, the rock it
wore, and the largest error of eq. 6 (or "recorded only").

**Mobility.** One law, M = (1 mm / D)^0.3 (`[sediments]`
`mobility_exponent`, ASSUMED; or `mobility`, one per sediment), is used
by every process without grain-size physics of its own (slope dispersion,
sheet flow, stream power, wave drift, coastal floods); the
log names them. Waves go by the settling speed, rivers by their transport
laws and tides by their critical velocities.

**Settings counted in steps.** `[checkpoint] every`, `export_every`,
`[carbonatePlatform] cellular_every`, the source order of the rivers
(step modulo the number of sources) and the maps of pelagic rain,
organic matter, slope failure, karst and cementation (they hold the whole
layer step) count layer steps; `[landformDynamics] substeps` and
`[carbonatePlatform] transport_substeps` are counted inside each
(sub-)step.

A new transport process is a `Process` subclass in `model/processes.py`
(`describe`, `prepare`, `run`, and `volumes()` for eq. 6) with its numerical work in `processes/`, a
settings class and table in `config.py`, and an entry in
`make_transport`.

Grid edges have no single rule. `[wave_fronts]` `west_edge` to
`north_edge` hold for the sediment moved by waves (onshore drift also stops
at a closed one); the other processes have their own, some closed and some
open, given with each in FILE_FORMATS.md, and the log gives what left the
grid where a process counts it.

Eq. 6 is not tested for coastal events, landform dynamics, the carbonate
platform, `[paleoEnvironment]` (producers and wind) or wave currents: they
do not report their volumes ("recorded only" in the log).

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
- There is no other precision: the single-precision mode of earlier
  versions has been removed.
- Rivers, turbidity currents and faults choose paths and cells by comparing
  levels, so a difference in the last digits can route a channel or place a
  lobe differently: local thicknesses differ, the deposited volume does not.
  `validation/compare.py --measure` measures such differences.

## Reproducible results

- Operations run in a fixed order.
- Division by zero gives IEEE inf/nan (`np.divide` under `np.errstate`).
- Node sets are visited in `(iy, ix)` order and distance lists are sorted by
  `(d², iy, ix)`.
- The numba code keeps the order of operations of the Python code (every
  operand of the engine's float type), so results are the same with and
  without numba.
- The compiled code is kept in `__pycache__` (or `NUMBA_CACHE_DIR`). When
  any source file of sedarch changes, each kernel is compiled again at its
  next use (`_jit.py`). Every
  set of argument types has its own file, so runs that start at the same
  time do not disturb each other.
- In numba code a value is taken to double with `np.float64(x)`, not
  `float(x)`: numba keeps `float()` of a float32 (such as a value read
  from a file) as float32, so `float(a) * float(b)` would be computed in
  single precision.

## The PDF of the user manual

`USER_MANUAL.pdf` is made from `USER_MANUAL.md` with
[pandoc](https://pandoc.org/) and [LibreOffice](https://www.libreoffice.org/).
Build it again after a change of the manual, from the `docs` folder:

```
pandoc -f gfm USER_MANUAL.md -o USER_MANUAL.docx
soffice --headless --convert-to pdf USER_MANUAL.docx
rm USER_MANUAL.docx
```

- Close LibreOffice first, or the second command may do nothing.
- On macOS `soffice` is
  `/Applications/LibreOffice.app/Contents/MacOS/soffice`.

**Known weakness of the river step.** The land a delta builds depends on the
size of the parts a step is split into (about a fifth less with parts 16 times
smaller, 8 random floors). Test 11 of `validation/river_benchmarks.py` fails
for this reason and keeps its limit.
