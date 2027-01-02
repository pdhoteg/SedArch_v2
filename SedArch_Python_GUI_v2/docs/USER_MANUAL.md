# SedArch user manual

This manual shows how to build, run and read SedArch models, from the
command line and in the GUI. Each process
and each structural regime is explained with a worked example: a run of
`examples/` that you can start in a few seconds, change and run again.

- Part I covers the ideas and a first run.
- Part II covers the sedimentary processes.
- Part III covers the structural regimes.
- Part IV covers reading, exporting and testing results, ensembles and
  long runs.

Every key is listed in [FILE_FORMATS.md](FILE_FORMATS.md), and this
manual points to its sections (§). The engine is described in
[ENGINE.md](ENGINE.md), and the GUI in the [README](../README.md).

All commands are run from the `SedArch_Python_GUI_v2` folder, after
`pip install -r requirements.txt` (see the README). A run is
`python -m sedarch run.toml`. The GUI is `python sedarch_gui.py`, and it
runs the same engine. The figures and measures use NumPy and Matplotlib
(SciPy for a few of them). With numba installed, runs are many times
faster and give the same results.

## Contents

**Part I: Getting started**
1. [How SedArch works](#1-how-sedarch-works)
2. [A first run](#2-a-first-run)
3. [Building your own model](#3-building-your-own-model)

**Part II: Sedimentary processes**

4. [Dispersion](#4-dispersion)
5. [Channels and turbidity currents](#5-channels-and-turbidity-currents)
6. [Waves and longshore currents](#6-waves-and-longshore-currents)
7. [Sheet flow](#7-sheet-flow)
8. [Tides](#8-tides)
9. [Carbonates: growth, factories, karst and cement](#9-carbonates-growth-factories-karst-and-cement)
10. [Pelagic rain and organic matter](#10-pelagic-rain-and-organic-matter)
11. [Eroding land: stream power, hillslopes and bedrock](#11-eroding-land-stream-power-hillslopes-and-bedrock)
12. [Slope failure](#12-slope-failure)
13. [Compaction and backstripping](#13-compaction-and-backstripping)
14. [Sea level](#14-sea-level)

**Part III: Structural regimes**

15. [Faults: the common ideas](#15-faults-the-common-ideas)
16. [Vertical tectonics from maps](#16-vertical-tectonics-from-maps)
17. [Extension](#17-extension)
18. [Strike-slip](#18-strike-slip)
19. [Compression: thrusts and folds](#19-compression-thrusts-and-folds)
20. [Flexure and thermal subsidence](#20-flexure-and-thermal-subsidence)
21. [Salt](#21-salt)
22. [Starting from an interpretation](#22-starting-from-an-interpretation)

**Part IV: Results and workflow**

23. [Reading the results](#23-reading-the-results)
24. [Export to other programs](#24-export-to-other-programs)
25. [Synthetic seismic and wells](#25-synthetic-seismic-and-wells)
26. [Provenance, facies, budget and systems tracts](#26-provenance-facies-budget-and-systems-tracts)
27. [Changing values, ensembles and calibration](#27-changing-values-ensembles-and-calibration)
28. [Long runs: checkpoints and stability](#28-long-runs-checkpoints-and-stability)
29. [Troubleshooting](#29-troubleshooting)
30. [Index of examples by topic](#30-index-of-examples-by-topic)

---

# Part I: Getting started

## 1. How SedArch works

**The grid.** A model is a regular grid of nodes, `nx` west–east by `ny`
south–north, `cellside` metres apart. In model coordinates, node
(ix, iy) is at x = ix · cellside and y = iy · cellside. `[grid]`
`xorigin`, `yorigin` and `rotation` place the grid in the world. The
examples use 160 × 100 nodes with 100 m cells (16 × 10 km).

**Sediments.** A model has a few sediment types, each given by a grain
diameter (`[sediments] diameters`, mm). Coarse grains move less readily
than fine ones (their transportability follows from the diameter).
Most examples use gravel (2 mm), sand (0.25 mm) and mud (0.02 mm). The
carbonate runs add a fourth type that grows in place. In the run file,
sediments are numbered from 1 (SED1, SED2, ...).

**Columns and layers.** Under every node is a column of layers, each
with its thickness of every sediment. The bottom layer is the
*basement*, with the composition `base_fractions`. Every time step adds
the step's deposit as new layers, and erosion removes material from the
top. A result therefore holds the full 3-D stratigraphy, and every step
can be read back as a surface.

**Time steps.** A run is `step_count` steps of `step_duration` ka
(`step_count` a whole number of at least 1, `step_duration` above 0;
other values stop the run with the file, line and key). The end of step
n is at start + n · step_duration, worked out anew every step. With
`[time] substeps = N` (default 1) each step is cut into N equal
sub-steps, and the processes run once in each. In each (sub-)step the
processes run in turn:
- tectonics and faults move the ground, before or after the transport
  (`[structure] order`);
- the transport processes move sediment;
- growth produces it in place;
- compaction thins what is buried;
- a few processes (karst, cementation, organic matter) act on what was
  deposited.

The surface, the composition and the maps of the step are then written
to the result, once a step whatever the sub-steps.

**The error of the step.** Running the processes one after another over
a step is an approximation (splitting of first order): a shorter step
or more sub-steps make its error smaller, not zero. On the test problem
of the stage 7 specification, halving the step halves the error. The
option `--check-step` measures it for a run file (chapter 28).

**What each process may do.** The surface is the top of the rock plus
the sediment above it, and only structure (tectonics, faults, salt,
flexure, thermal subsidence) may raise the rock. After each process the
run checks that this holds, and that the volume of sediment changed by
what the process took in (supply, growth, rain) less what it gave out
(over the grid edges, dissolved) and the rock it wore. A process that
breaks either stops the run with its name, the time and the amount; the
result file up to that step is kept. The log ends with the balance of
every process.

**Process groups.** Each process is written as a table in the run file.
A process that can occur several times with different settings is an
array of tables: `[[channel]]`, `[[growth]]`, `[[fault]]`, ... Each
`[[...]]` table is one *group*. A group's `factor` sets its strength,
and a factor of 0 turns it off. Processes that exist once are single
tables: `[tide]`, `[salt]`, `[flexure]`, ...

**Curves and maps.** Most strengths can be varied:
- through time, with `time_curve` (a factor against time in ka);
- with elevation, with `level_curve` (a factor against elevation
  relative to sea level, m);
- across the grid, with `map` (a factor at each node).

A curve is a list of `[x, value]` points, interpolated linearly and held
constant beyond its ends. It is written inline, or kept in its own file
and read with `{ include = "file.toml" }`. A map is a `.grid` file
(§2), a table of values, or points in world coordinates (§3).

**Explicit schemes.** Diffusion and most transport are explicit: each
step is split into increments small enough to keep them stable. SedArch
records what every scheme needed, and the log ends with a table of it
(chapter 28).

**Precision.** The engine computes in double precision only. The
stored example results are double precision. Most numbers in the
examples' `NOTE.md` come from single-precision runs of an earlier
version, so they are approximate for the stored results. A note that
gives the double-precision numbers says so.

## 2. A first run

Run the river-dominated delta:

```bash
python -m sedarch examples/04_birdsfoot_lobes/run.toml
```

The log shows the input as SedArch understood it, one line per step, and
at the end the time taken, the sediment budget and the stability table.
The result is `examples/04_birdsfoot_lobes/output/result.gridb`.

Look at it:

```bash
python examples/check_examples.py 04_birdsfoot_lobes
```

This prints measures of the deposit: volume, area, thickness,
composition, the movement of the shoreline and the slope. It also draws
`output/summary.png`, which shows:
- the initial and final surface;
- the deposit thickness and its composition;
- two cross-sections coloured by sediment.

The example's `NOTE.md` names its real analog (the Wax Lake Delta) and
says which values to compare.

Now open `examples/04_birdsfoot_lobes/run.toml`:

```toml
[sediments]
diameters = [2, 0.18, 0.004]  # mm
base_fractions = [0, 0.4, 0.6]

[time]
start = 0
step_duration = 0.001  # ka
step_count = 43  # 0.043 ka in all
sealevel = 0  # m
sealevel_curve = [[0, 0]]  # constant

[[dispersion]]
factor = 0.02  # m2/ka
level_curve = { include = "examples/04_birdsfoot_lobes/curves/disp_level.toml" }

[[channel]]  # Wax Lake Outlet
factor = 1
mud_with_sand = 0.49
flood_share = 0.06
sources = [  # x (m), y (m), water (m3/s), sediment of each type (m3/s)
  [100, 5000, 4800, 0, 0.09184, 0.4184],
]
```

(The comments of the file, which give the source of each value, are left
out here.) A river enters at the middle of the west edge, carrying
4800 m³/s of water in flood, sand and mud. Dispersion spreads what it
brings. Its `level_curve` makes dispersion ten times stronger at sea
level, where waves and currents work, than on the land or the deep sea
floor.

Change one value without editing the file, and send the result
elsewhere:

```bash
python -m sedarch examples/04_birdsfoot_lobes/run.toml \
  --set "channel[1].sources[1][5]=0.18368" \
  --set "output='my_runs/sandier/result.gridb'"
```

With twice the sand supply, compare the shoreline and the sand
fraction that `check_examples.py` prints with those of the stored run.
`--set` is explained in chapter 27.

**In the GUI.** `python sedarch_gui.py examples/04_birdsfoot_lobes/run.toml`
opens the run file in the **Input Editor** tab. The form fields change
the common keys (grid, sediments, sea-level curve, the first dispersion
and growth groups). The raw TOML text below them is the whole file. In
the GUI:
- **Run** starts the engine in the background, with a progress bar, the
  log and a preview of the surface after every step. **Stop** stops the
  run after the current step.
- **Check** shows the measures, the example's `NOTE.md` and the summary
  figure, as `check_examples.py` does.
- **Batch Run** runs several run files at a time.
- **Visualize** shows maps and sections of any result.
- **Compare** compares two runs.

A run in the GUI writes the same result as `python -m sedarch` run from
the run folder. **File → Copy Run as New Project…** copies a run file
and every file it names into a new folder. This is the easiest way to
start from an example (chapter 3). The README describes every tab.

## 3. Building your own model

Start from the example closest to your setting (chapter 30), copy its
run file, and change it step by step:

```bash
mkdir -p my_runs
cp examples/10_lagoon_ring/run.toml my_runs/lagoon.toml
```

Change `output` first, so you do not overwrite the example's result.

**Grid and bathymetry.** The starting surface is the bathymetry. It can
be given in any of these ways:
- a `.grid` map: `[bathymetry] file = "maps/bathymetry.grid"`. Its header
  gives `NX`, `NY` and `CELLSIDE`, and its rows run south to north (§2).
- an inclined plane: `plane = { z0 = -10, slope_x = -0.002, slope_y = 0 }`,
  with `[grid] nx`, `ny` and `cellside`.
- a table of values in the run file: `values = [[...], ...]`.
- an interpretation export in world coordinates (X Y Z points, `.evg`,
  IRAP grid). It is resampled on the grid, which is placed by `[grid]`
  `xorigin`, `yorigin`, `rotation` and `cellside`. Use `z_factor = -1`
  for depths that are positive down (§3, chapter 22).

Every other map must have the size of the bathymetry.

**Sediments.** Use as few types as the question needs, since every type
costs time. `base_fractions` gives the composition of the basement, as
one number per type or one map per type. It matters wherever the
basement is eroded.

`mixing_depth` (m, default 0.1, ASSUMED) is the thickness of the top of
the bed that sheet flow, floods, waves and wave currents mix and
sort. A bed that loses its mobile grains becomes coarser and protects
what lies below. Only loose sediment is mixed; bare basement is worn away as
it lies. Limit: a cover of any thickness, however thin, protects the basement
completely until it is gone. In some cases these equations give false
oscillations of the grain size whose size depends on the grid. Before you
interpret patterns only a few cells wide, repeat the run with another cell
size and another `mixing_depth` (FILE_FORMATS, section 4z3).

**Time and sea level.** `[time] start` (ka), `step_duration` (ka),
`step_count`, the initial `sealevel` (m) and `sealevel_curve`.
- Shorter steps give more layers and a finer stratigraphy. Results
  depend on the step length, as they do on the grid size.
- Steps of 2–10 ka suit most basin-scale questions.
- Times may run into the future: a run is not tied to the present.

**Output.**
- `output` is the result file: `.gridb` (binary, smaller and faster) or
  `.grid` (text).
- `export` lists files to write after the run (chapter 24).
- `[maps] erosion = true` adds maps of the erosion of every step and of
  the exhumation since the start.

**Splitting and reusing files.**
- `include = "common.toml"` merges another TOML file into the run file.
  Keys already in the run file win.
- A long run can be built in parts: `continue_from = "earlier/result.gridb"`
  starts from the last state of an earlier result. `[grid]`,
  `[bathymetry]` and `[sediments]` then come from that result.
- Several run files can be given at once
  (`python -m sedarch a.toml b.toml`), and they run in turn.

**Paths** are taken from the folder you run in. Set the environment
variable `SEDARCH_RUN_RELATIVE` to take them from the run file's folder
instead.

**Checks.** A misspelled key, a wrong type, a map of the wrong size or a
missing `factor` stops the run at once, with the file, the line and the
reason. Nothing is silently ignored.

---

# Part II: Sedimentary processes

Each chapter gives:
- what the process does;
- the example that shows it, with the part of its run file;
- what to look at in the result;
- what to try next.

## 4. Dispersion

**What it does.** Dispersion is the diffusion of sediment down slope:
the flux is proportional to the slope, and fine grains move more
readily than coarse ones. The mass of every size is kept (equations:
`FILE_FORMATS.md`, section 4z4). It stands for all the small-scale processes
(creep, wash, storms, gravity flows) that smooth the surface and spread
sediment away from where it arrives. Nodes are processed from the
highest down, and each passes what it erodes to its lower neighbours.

**Example 04_birdsfoot_lobes** (above):

```toml
[[dispersion]]
factor = 0.02  # m2/ka
level_curve = { include = "examples/04_birdsfoot_lobes/curves/disp_level.toml" }
```

with the curve

```toml
# dispersion multiplier vs elevation above sea level (m)
curve = [[-200, 0.5], [-60, 1], [-30, 2], [-15, 4], [-5, 8], [0, 10],
         [5, 2], [20, 1], [100, 1.5], [400, 3]]
```

The diffusivity (m²/ka) of 1 mm sand is `diffusivity` times the curve's
value at the elevation. `factor` is the old key of this file:
`diffusivity` = 10000 × `factor`, here 200 m²/ka.
- The peak at sea level makes a delta front and shoreface.
- The low value below 60 m keeps mud on the basin floor.
- Rising values on high ground stand for steeper, faster-eroding slopes.

**Also:**
- `time_curve` changes the strength through time (for the climate);
- `map` changes it from place to place (soft and hard substrates, for
  example);
- several `[[dispersion]]` groups add up;
- `mobility` in a group gives each size its own strength there (0: not
  moved), so that sand and mud can have different curves.

**Look at:** the shape of the delta front and its slope in the
sections of `summary.png`.

**Try:**
- Double `factor` (or `diffusivity`): the delta is smoother and more lobate, with gentler
  foresets.
- Halve it: the delta is steeper and more digitate.

## 5. Rivers, deltas and turbidity currents

**What it does.** Water and sediment enter at point sources. A river takes
the steepest way down, in any direction to the grid, to the sea, a lake or
the grid edge, and shapes its own bed until it can carry its load
(FILE_FORMATS 4z6):

- its width, depth and slope come from the water and the grain size, by the
  fit to 60 measured sand-bed rivers (Wilkerson and Parker 2011) or, for a
  load of 2 mm or more, to 72 gravel-bed rivers (Parker et al. 2007; they
  use the median of the bed surface, the model the mean of the load: an
  approximation);
- it lays sediment where it carries more than it can and takes it up where
  it can carry more; mud goes on to standing water, except one part laid
  with each part of sand and gravel on land (`mud_with_sand`);
- in the sea and in lakes the load settles as the water spreads, the
  coarse first; a lake lets through what it does not keep;
- when its bed has risen by 0.8 channel depths (`avulsion_depths`) the
  river changes course;
- when its mouth has moved 10 channel widths (`mouth_bar_widths`) the river
  goes round its mouth bar, so a delta grows as a lobe and not as a jetty;
- with `bank_migration` above 0 the course bends and its loops are cut off.

**All the supply enters the model.** The sediment of a source row is the
volume laid down (pores included) as a long-term mean rate over the run, in
m³/s, whatever the step length. What leaves over
the grid edges is written in the log at the end of the run (with what the
river cut from the basement below all the layers, if any), with the share
of the time the river was in flood (`flood_share`, 0.1 unless you give it).

**The flood share is set by the water, not the sediment.** The default 0.1 is
the median of 201 gauged rivers (Hayden et al. 2021; 5 to 95 per cent: 0.0064
to 0.73). While in flood the river gets supply / flood share: with less than
it can carry it erodes its bed (with no supply at all too), with more it
builds it up. Doubling the flood share doubles the time the river works on
its bed with the same sediment.

**Run files from before 22 Dec 2026** gave the supply by the old rule: the
old river code added each rate × 3.1e6 s every step, whatever the step
length. Convert such a value to a mean rate as value × 3.1e6 /
(step_duration in s), 1 ka = 1000 × 365.25 × 86400 s. The examples and case
studies were converted on 22 Dec 2026; a comment above `sources` says so.

**The converted examples are demonstrations, not real cases.** Their
supplies have not been calibrated; they are far below what natural rivers
of their water carry. Examples 01, 02, 04, 06 and 21 carry a measured
supply (see their `NOTE.md`). The case studies
carry the natural supply of their papers (0.4 km³/ka). For a real case,
give the supply of the natural river.

**Example 04_birdsfoot_lobes:** one river, 4800 m³/s, at x = 100 m,
y = 5000 m. A source row is

```
[x (m), y (m), water in flood (m3/s), SED1, SED2, ... (m3/s)]
```

so a three-sediment model has six numbers per source. A group may have
several sources, and a model may have several groups with different
settings. Deltas are round: fingers need levees and cohesive banks, which
are not modelled.

| Key in `[[channel]]` | Default | Meaning |
|---|---|---|
| `factor` | 1 | water of every source times this |
| `sources` | | x, y, water, supply of each sediment, one row per source |
| `time_curve` | 1 | the water through time |
| `flood_share` | 0.1 | load of the mean year over that of a year all in flood, above 0 to 1; not the share of days above bankfull |
| `mud_with_sand` | 1 | parts of mud laid on land with each part of sand and gravel (a crude value, ASSUMED) |
| `avulsion_depths` | 0.8 | rise of the bed, in depths, at which the river changes course (measured: mostly 0.5 to 1.1, far less in some deltas) |
| `mouth_bar_widths` | 10 | distance a mouth moves before the river goes round its bar, in channel widths |
| `bank_migration` | 0 | k: bend migration, share of the width per year (0: no bends) |
| `old_bank_speed` | 1 | bank speed in ground not yet reworked, share of that in its own deposits |
| `mud_bank_speed` | | bank speed in mud, share of that in the river's own belt, above 0 to 1 (with `bank_migration`); not given: mud slows nothing |
| `bank_height` | true | high banks and rock of `erodibility` 0 slow the bends (with `bank_migration`) |
| `full_width` | false | the bed is as wide as the river, not one cell |
| `mud_plugs` | false | loops cut off fill with the river's mud (with `bank_migration` and `belt_to_depth`) |
| `belt_to_depth` | false | the ground under the river becomes belt down to its depth |
| `avulsion_above_plain` | false | change of course by the height of the bed above the plain, not by its rise |
| `flood_mud_length` | 0 | m: distance over which flood mud on the plain thins (0: none); measured 750 to 2550 m |
| `flood_mud_far_share` | none | share of the rise of the river far out on the plain, 0 to 1; give it with the length; measured 0 to about 0.25 |

For `bank_migration`, Sylvester et al. (2019) give about 0.04 to 0.13 per
year for the Juruá, one of the fastest rivers known: a smaller value is the
safer start. With 0.02 per year a river of 5000 m³/s builds a belt of bends
about 16 widths wide in 5000 years and 40 in 20 000, while it keeps its
course.

**Turbidity currents. Example 13_basin_floor_lobes:** a group with
`event_period` and `event_duration` is a turbidity current, a short flow
under water (FILE_FORMATS 4z7):

```toml
[[channel]]  # sandy flows, six from 10 to 7 ka ago
factor = 1
event_period = 0.5  # ka between events
event_duration = 92700  # s
source_width = 1000  # m
source_thickness = 10  # m
time_curve = [[-10, 1], [-7, 1], [-6.9, 0], [0, 0]]  # none after 7 ka ago
sources = [
  [40500, 31750, 15000, 88.67, 35.92, 83.82],  # x, y, water, sediments (m3/s)
]
```

A current under water cannot be thicker than the water. If the inflow of a
source does not fit in the depth over it, it is made as thick as the water and
wider (the log says so); if it would have to be wider than the grid, the run
stops and names the line of `sources`: lower the water discharge or put the
source in deeper water. A source whose own deposit has made the water too
shallow sends no more currents. A current that meets ground it cannot run up,
such as the side of a hollow it has worn, ends there and fills it.

A current thicker than the banks of its channel spills over them, most at the
outer side of a bend: the part above the bank, mostly fine mud, goes on as a
current of its own. For this the channel and its banks must be on the map:
use cells smaller than the channel is wide. A current that ends in a closed
basin makes a cloud there and its sediment settles in it; if the basin fills
up to its sill, what is left goes on over the sill. The log says how much
settled in closed basins, how much around ends on open ground, and how much
left over the edges of the grid.

One current comes every `event_period` ka and lasts `event_duration`
seconds. It takes the steepest way down, speeds up or slows down with the
slope, takes up sediment where it is fast and lays it down where it slows,
the coarse first; it spreads on open floor and follows valleys. The sediment
of a source is its discharge in grains (m³/s) during the event, not a
long-term mean. The optional keys are `drag`, `spreading_angle`,
`source_width`, `source_thickness`, and for mud `mud_critical_stress` and
`mud_erosion_rate`: mud is cohesive, and a current takes it up only where the
stress on the bed passes the first (default 0.7 Pa), at a rate set by the
second (default 7·10⁻⁵ kg m⁻² s⁻¹). Both defaults are assumed. Mud
settles only where the current is weak (a stress on the bed of about 0.1 Pa,
`fresh_mud_stress`; `fresh_mud_rate` is how fast it goes above that) or
carries much of it; a strong current takes it farther. These two come from the
mud of one lake in Florida and are assumed for marine mud. Where a current
divides depends on small differences of the bed and on the cell size, so take
the volumes of single lobes as one likely outcome. Example 13 runs measured
flows on the real floor of Navy Fan and lists what it meets and what it
misses (its NOTE.md). Example 14 buries gullies of the slope off northern
California under mud. The gullies are put in and the values of its currents are
assumed, so it does not show how gullies start, grow or fill.

Flows of different kinds in one run are groups of their own, each with its
`event_period` and a `time_curve` that is 0 while that kind does not come
(example 13: six sandy flows, then a muddy one).

**Look at:** changes of course and lobe switching in the thickness map; the
coarse river deposits, the sand of the delta front and the mud beyond it in
the sections.

**Try:**
- Set `bank_migration` to 0 in example 03 (and leave out `mud_bank_speed` and
  `bank_height`): the river lies straight between its changes of course and
  lays narrow belts. With it, bends sweep most of the valley.
- Lower `avulsion_depths` (0.8 → 0.5): the river changes course more often
  and the delta is rounder.
- Add a second source with a different composition (example 11: a river
  beside a reef; example 53: rift fans).

## 6. Waves and longshore currents

**What it does.** `[[wave]]` brings wave energy from offshore sources.
The waves bend over the sea floor (refraction), lose power to the friction of
the bed and break where the water becomes too shallow for them. Where
`sed_factor` is above 0 they also carry sediment down the slope of the bed,
the more the stronger they are and the finer the grains (Bailard 1981); they
carry nothing on to land. The equations, the papers behind every number and
their limits are in FILE_FORMATS section 4z5. `[wave_fronts]` `transport =
"shoreface"` chooses the detailed waves instead: they also carry each grain
size towards the shore and are usually slower.
The sediment moved by the "average" waves is computed in sub-steps that
keep each cell from changing, or sending out, more than a set multiple of its
mixing layer (FILE_FORMATS section 4z5). Where mud lies in shallow water
this needs many sub-steps, and such runs take minutes rather than seconds.
A sub-step that leaves a cell standing above or below all its surroundings by
more than the mixing layer is taken again in shorter parts, which matters most
in the first step of a run that starts on bare rock.
Two runs of one file give the same result, but runs made with a different
numerical limit or version can end metres apart in places, because small
differences grow from step to step: compare runs of one version only.
`[wave_currents]` adds the current that waves drive along the shore when
they break at an angle, and the sand it carries (longshore drift). The drift
builds spits and deflects river mouths. It follows published equations
(Longuet-Higgins 1970; CERC 1984; FILE_FORMATS 4z5b); the table alone is
enough, its keys have published defaults. Only sand moves. Nothing comes in
over the edges of the grid unless you say so: give the edge the drift comes
from a supply (`south_inflow = [0, 0.02, 0]`, m³/s of each sediment), or keep
it far from the part that matters in a short run. The drift of
strong waves acting all the time is large (waves 3 m high at an angle can carry
some million m³ a year). Away from the edges a uniform beach stays uniform over
steps of any length. With `transport = "average"` the waves are computed once a
step, though, so where the drift changes the coast much within a step the
result depends on the step: compare with shorter steps (FILE_FORMATS 4z5b).

**Example 05_cuspate_wavefront** (a wave-dominated delta):

```toml
[[wave]]
factor = 1
sed_factor = 0.3  # waves move sediment
sources = [  # azimuth (deg), amplitude (m), period (s)
  [90, 1.5, 8],
]
```

The waves come from the east (azimuth 90°) with an amplitude of 1.5 m,
which is a height of 3 m, and an 8 s period, onto the river
of example 04. The delta becomes cuspate, with
straight, smooth beach ridges.

**Numbers to give:**
- `factor` multiplies the wave height, so the power goes with its square.
- `sed_factor` multiplies the sediment the waves carry. Default 1: the
  published rates; 0: the waves move none (example 05 takes 0.3).
- `[sediments]` `roughness` (m, one per sediment) is the roughness of a bed
  made of that sediment; default 2.5 × its diameter. Rougher beds take more
  power from the waves. For reef framework take 0.16 m, measured on a reef
  flat (Lowe et al. 2005). The friction factor is that of Swart (1974, as
  given by Soulsby 1997, eq. 60); it matches the 0.28 measured on that reef
  flat, while Soulsby's eq. 62a, which gives 0.18 there, was not taken.
- `[sediments]` `mixing_depth` (default 0.1 m, the depth burrowing animals
  mix) is the thickness whose grains the waves carry; in the surf zone it is
  thicker, 1.86 × wave height × slope (Ferreira et al. 2000).
- The energy map is the power spent per area (W/m²) times a reference length
  of 100 m, so it is in W/m, whatever the size of the cells. The energy curves
  of growth and fuzzy sets of `wave_energy` refer to it.

With `transport = "shoreface"` these differ:
- `factor` is the share of the time the waves act, 0 to 1. It multiplies the
  energy and the sediment moved, not the height; the shares of all sources
  that act at one time must add up to 1 at most.
- `sed_factor` 1 is the sediment moved as calculated; its default is 0.
  Values of 0.01 to 0.1 are usual: waves of one size at full strength all the time would wear the
  coast down within a few steps.
- The energy map is the power lost, in W/m².
- The sediment crosses the edges of the grid where the sea is over them;
  `west_edge` and the other edge keys set the rule (FILE_FORMATS 4z5).

**Example 22_longshore_spit:**

```toml
[[wave]]
factor = 1
sed_factor = 0.1  # waves move sediment
sources = [[120, 1.5, 9]]  # oblique: from the east-south-east

[wave_currents]  # longshore current and sand drift, published equations
transport_coefficient = 0.39  # of the CERC (1984) drift, significant height
drag = 0.01  # bottom friction of the current
mixing = 0.2  # lateral mixing across the surf zone
breaker_index = 0.78  # breaking height over depth
```

The oblique waves drive a current along the coast that carries sand
northward. The published drift of these waves is large (some million m³ a
year), so the sand moves far within one step of 2000 years; the full 50 steps
take a few minutes. Nothing comes in over the south edge unless you ask for
it, and the small river gives little sand: the shoreface is worn and its sand
laid down in deeper water, and no spit grows across the bay mouth.

**Look at:** the wave energy (`WAVE_ERG_MAP`) and the current maps
(`WAVE_CUR_VX_MAP`, `WAVE_CUR_VY_MAP`) of each step. Also look at the
lobe of sand round the corner in the final surface and the thickness map.

**Try:**
- Change the azimuth of the waves (90° straight on, 150° more oblique).
- Halve `[wave_currents] transport_coefficient` (its value is uncertain).
- Add `south_inflow = [0, 0.01, 0]` to `[wave_currents]`: a supply of sand
  from the coast south of the grid, with steps of 0.02 ka.
- Example 07 shows a strandplain built by waves alone.

**Wave fronts. Example 90_wave_fronts_shoal_breakwater:**
With `transport = "shoreface"` the waves are followed crest by crest over the bathymetry by the Huygens
principle (Tetzlaff 2005). The energy travels along the crest normals, so
the waves bend towards shallow water, focus behind a shoal and spread into
the shelter behind a breakwater gap. They lose energy to bottom friction and
by breaking, as irregular waves do: the highest break first (Battjes and
Janssen 1978). The other keys of `[wave_fronts]` belong to these waves
and need this line.

```toml
[[wave]]
factor = 1
sed_factor = 1  # waves move sediment at the calculated rate
sources = [[270, 1.0, 8]]  # from the west, 2 m high, 8 s

[wave_fronts]  # Huygens fronts (Tetzlaff 2005)
transport = "shoreface"  # followed in detail
roughness = 0.000625  # m: 2.5 x 0.25 mm sand (Swart friction)
```

**Look at:** `WAVE_HEIGHT` and `WAVE_ERG_MAP` (the power lost, W/m²):
the bright band behind the shoal and the low waves behind the
breakwater. The run is a storm of 24 hours in 4 steps of 6 hours: such
waves do not last, and in years they would wear the breakwater away,
which is loose sand here.

**Try:**
- `neighbours = 16`: Tetzlaff's own shortest-path fronts (more angular).
- `roughness = 0`: no friction, so all the energy reaches the surf zone.
- `breaking = "limit"`: all waves break at the same, sharp limit, as in
  older versions. Older files that give a number keep their meaning.
- `max_change = 0.5`: the waves are computed again more often (default: when
  the bed has changed by 1 m).
- `onshore_efficiency = 1e-4`: onshore drift of what the waves lift, in
  place of the onshore part of their own transport (a sensitivity setting; no
  published value).

## 7. Sheet flow

**What it does.** `[[sheet_flow]]` is unconfined flow from rain over
source areas. The water runs downhill, split among the lower neighbours
by slope.
- It carries an amount of sediment set by its discharge and slope,
  eroding below that and depositing above it. Mobile grains leave the bed
  first and the least mobile grains settle first.
- At the sea, coarse grains fill the water near the entry up to sea
  level, and fines spread offshore as a plume. `plume_length` is the
  decay length of the finest sediment. Fines too stop at sea level; where
  the sea near the mouth is full they go to the nearest water with room.

**Example 23_sheetflood_fan_delta:**

```toml
[[sheet_flow]]  # rain over the catchment
factor = 0.07  # water (m3/s) per unit of the source map
sed_factor = 2e+06  # sediment (m3) per m3/s of water, unit slope and ka
plume_length = 2000  # m
map = "examples/23_sheetflood_fan_delta/maps/catchment.grid"
```

The map marks the catchment, and the factor turns it into water. A
gravelly fan delta builds where the flood reaches the sea.

**Look at:** the discharge and flow depth maps (`SFLOW_DISCHARGE_MAP`,
`SFLOW_DEPTH_MAP`) and the grain-size grading from apex to toe.

**Try:** halve `plume_length` to keep the mud nearer the shore.

## 8. Tides

**What it does.** `[tide]` computes the tidal prism of every bay and
estuary: the water that fills and drains it in each tide. The prism
crosses to the sea at the grid edges, against the friction of the bed,
and gives a peak current. Where the
current exceeds a sediment's `critical_velocity`, the bed erodes, until
the channel is deep enough to carry its prism. The tide spreads the load
mostly along the current. Sand stays near the channels, and mud settles
on the flats where the current is weak. Load that reaches the open sea at
the grid edges leaves the model; the log says how much.

**Mind the size.** The current grows with the length of the estuary. A
bay of 10 km with a 4 m range has only a few tenths of a m/s; currents of
1 m/s and more, as in the Severn or the Fly, need estuaries of 100 km.
Example 06_tidal_funnel is the Fly at its real size; its `NOTE.md` compares
the run with the measured sediment budget.

**Firm old ground.** Every bed erodes until its peak current is down to its
`critical_velocity`. Where the ground at the start is firmer than fresh
sediment, make it a sediment of its own with a higher `critical_velocity`
and give it all of `base_fractions`, as in 06_tidal_funnel. It keeps that
value when it is eroded and laid down again.

**Example 42_macrotidal_estuary:**

```toml
[tide]  # semidiurnal tide
range = 4  # m, tidal range
factor = 0.02  # m/ka, erosion rate scale
critical_velocity = [1, 0.35, 0.2]  # m/s, per sediment
```

A river enters a funnel-shaped bay, 9 km long, with a 4 m tide. The
currents reach 0.3 to 0.4 m/s: enough to move the mud, hardly the sand.
The head of the bay fills, and its floor deepens evenly to the sea.

**Look at:** `TIDE_VELOCITY_MAP` (peak m/s) and the bed change along the
bay.

**Try:**
- Range 2 m against range 6 m.
- `time_curve` for a changing tidal range.
- Example 56 is a ria with a slow-settling mud (chapter 28).

## 9. Carbonates: growth, factories, karst and cement

**Growth.** `[[growth]]` produces sediment `sed_id` in place at `factor`
m/ka, times its curves:
- `level_curve`: against elevation relative to sea level (the depth
  window of the factory);
- or the light law instead of it: G = `factor` tanh((I0/Ik) e^(−k w))
  at water depth w (Bosscher and Schlager 1992), from `surface_light`
  (I0), `saturating_light` (Ik), both in µE/m²/s, and
  `light_extinction` (k, 1/m). They give G_m 10-15 m/ka, I0 2000-2250,
  Ik 50-450 and k 0.04-0.16 for reefs; Schlager (1981) finds about
  1 m/ka over long times;
- `energy_curve`: against wave energy (the power waves lose there);
- `bed_speed_curve`: against the largest speed of the waves at the bed (m/s),
  which tells an exposed reef front from a sheltered lagoon. It needs
  `[[wave]]`; the fastest waves of all groups count, so give the storms too.
  Graus and Macintyre (1989) give 0.6 to 4 m/s for Caribbean reefs. With
  `bed_speed_slope` (degrees; theirs is 30) the curve is left out where the
  bed is steeper, since no loose sediment stays there. `WAVE_BED_SPEED` in
  the result shows the speed;
- `clarity_curve`: against the turbidity from incoming clastics. The
  mud that is not grown is spread over a length L = √(D h / w_s) in each
  wet cell (h the water depth, w_s the settling speed of the finest
  sediment, Soulsby 1997), with the mixing D = `mud_mixing` (m²/s,
  default 0.3, ASSUMED: not well known; with h = 10 m and fine silt it
  gives about 170 m). `clarity_distance` (m) sets L itself instead;
  give one of them, with the same value in every group that gives it;
- `time_curve` and `map`.

A group with none of `level_curve`, the light keys, `factory` or fuzzy
rules grows at its rate at any height: a sediment supply. The light law,
the factories and fuzzy rules grow nothing above sea level; a
`level_curve` is used as given. A `factor`, `map` or curve value below 0
stops the run with an error.

Growth is solved exactly over each step (no sub-steps): a reef that
reaches sea level is held there and keeps up with a rising sea, one that
falls behind drowns at the depth where its growth no longer matches the
rise. The result does not depend on the length of the steps (within
10⁻⁴ m, a numerical tolerance ASSUMED for curves that change in time).
Where two groups meet at sea level, for example a reef that only grows
under water and a supply that grows at any height, the surface is held at
sea level and the reef gets the rise that the supply leaves over.

**Example 09_windward_rim** (one of its two wave groups and one of its three
growth groups):

```toml
[[wave]]  # the largest waves outside hurricanes
factor = 7.1e-5  # share of the time: 1 of 14000 records
sed_factor = 1
sources = [[74.5, 1.344, 9.1]]

[[growth]]  # bound reef
factor = 3.366  # m/ka
sed_id = 1
level_curve = { include = "examples/09_windward_rim/curves/reef_level.toml" }
bed_speed_curve = { include = "examples/09_windward_rim/curves/reef_speed.toml" }
bed_speed_slope = 30  # degrees
```

The level curve lets growth fall in a straight line from the surface to
nothing at 51 m, with none above sea level. The speed curve lets the reef
grow only where the storm moves the water at the bed faster than 0.6 m/s
(and slower than 4). A reef grows up to the sea on the windward (eastern)
side and stops the waves; behind it the water is slow, only a little sand
settles, and a lagoon stays.

**Carbonate factories. Example 48_carbonate_factory_ramp:** each group
has a `factory` that fills in the curves it does not give:

```toml
[[growth]]  # photozoan shoal grains
factor = 1
sed_id = 4
factory = "tropical"
[[growth]]  # heterozoan skeletal sand
factor = 0.2
sed_id = 5
factory = "cool_water"
[[growth]]  # microbial micrite on patches
factor = 0.4
sed_id = 6
factory = "mud_mound"
map = "examples/48_carbonate_factory_ramp/maps/mound_patches.grid"
```

- `tropical`: shallow, light-dependent (the light law with I0/Ik = 10
  and k = 0.08 /m), stopped by turbid water.
- `cool_water`: grows over a much deeper window.
- `mud_mound`: grows deeper still, here only on the patches of its map.

**Fuzzy rules. Example 91_fuzzy_carbonate_platform:** instead of
curves, a `[[growth]]` group can take its rate from fuzzy rules
(Nordlund 1999). Sets say what "photic", "exposed" or "muddy" mean; rules
combine them into a growth set:

```toml
[[fuzzy_set]]  # light (Bosscher and Schlager 1992)
name = "photic"
variable = "water_depth"
points = [[0, 1], [20, 1], [40, 0]]  # m, degree

[[fuzzy_set]]
name = "fast"
variable = "growth"
points = [[0.9, 0], [1, 1], [1.1, 0]]  # m/ka, degree

[[fuzzy_rule]]  # reef
when = ["photic", "exposed", "not muddy"]
then = "fast"
```

The variables are `water_depth`, `wave_energy`, `clastic_rate` and
`slope`. A reef grows fast where the water is shallow, clear and
exposed, a lagoon moderately where it is sheltered, the dim shelf slowly,
and nothing grows in the mud of the river plume.

**Light factories and their automaton. Example 92_light_factory_mosaic:**
`[carbonatePlatform]` grows each factory by light, P = max_rate
tanh(I e^(-k w) / I_k) (Bosscher and Schlager 1992), and an automaton
(Burgess 2013) decides which factory holds each node:

```toml
[carbonatePlatform]
insolation = 400  # W/m2

[[carbonatePlatform.factory]]
name = "euphotic"
sediment = 1
max_rate = 0.5  # m/ka
extinction = 0.8  # 1/m
saturation = 60  # W/m2
```

Add an oligophotic (0.4 m/ka, 0.1 1/m) and an aphotic (0.1 m/ka,
0.005 1/m) factory and the three share the sea floor in a shifting
mosaic. Near the shore the platform keeps up with the rising sea;
offshore it drowns. The automaton is the one of CarboCAT: a node stays
held with 4 to 10 like neighbours in its 5 x 5 square and is taken with 6
to 10. `CARB_OCCUPANT` maps who holds each node, `CARB_<NAME>` what each
factory laid.

**Dry nodes and light limits. Example 93_exposed_factory_cycles:** the
options of the CarboCAT codes tie the automaton to the sea. With

```toml
[carbonatePlatform]
on_exposure = "dormant"  # dry nodes keep their factory until they flood
edges = "wrap"

[[carbonatePlatform.factory]]
max_depth = "light"      # barred where the light factor is below 1e-6
```

a sea-level fall freezes the factories of the exposed nodes and the
rise wakes them again (Burgess 2013). Per factory you can also give its
own `survive`, `colonise` and `reach`, a production that depends on the
number of like neighbours (`neighbour_production`), a bell-shaped depth
curve (`profile = "bell"`) and a range of wave energy; for the
platform, neighbours weighed by their depth difference and a production
curve in time (section 4z2 of FILE_FORMATS.md). Example 93 rebuilds
Model Run 2 of Burgess (2013), two eustatic cycles on a subsiding
platform.

**Loose carbonate on the move. Example 94_active_layer_ramp:** with

```toml
[carbonatePlatform]
settling_half_life = 0.1  # ka: the loose layer settles with this half-life
breakdown_rate = 0.05     # m/ka of the deposit taken back under water

[[carbonatePlatform.factory]]
slope_transport = 50000   # m/ka per unit slope (50 m/yr)
drift_speed = 0           # m/ka: wave drift, largest at 0.72 / drift_decay m
```

what the factories make is not laid in place: it joins a loose layer on
the sea floor that moves down the slope (and with the wave drift, in a
fixed direction or towards the shallows) and settles as
`transported_sediment` (Hidding et al. 2026, after Paola et al. 1992).
Broken-down deposit keeps the layer stocked, and the floor then
diffuses with D = slope_transport x breakdown_rate x half-life / ln 2.
`CARB_ACTIVE_LAYER` and `CARB_SETTLED` map the loose layer and what
settled. Example 94 is the baseline run of CarboKitten: three factories
on a ramp under a 4 m sea-level swing, with edges mirrored in x and
periodic in y, as their coast (`edges = ["mirror", "wrap"]`; our mirror
reflects about the edge node, as CarboCAT; `edges` takes one value, or
one per axis).

**A trade-wind atoll. Example 95_trade_wind_atoll** is our own set-up,
not a published run: a flat-topped volcanic cone subsides under
greenhouse sea-level cycles while the three factories of example 94 feed
an active layer that drifts west with the trade-wind waves
(`drift_direction = 270`). The check compares the windward (east) and
leeward (west) halves: deposit, sediment, flank dip and how far the
platform top reaches each way.

**Onshore transport. Example 98_onshore_island_progradation:**

```toml
[carbonatePlatform]
shallowest_production = 1       # m: none in the intertidal zone
tidal_range = 1                 # m: statistics classes intertidal, supratidal
onshore_transport = "refracted" # or "straight"
onshore_direction = "north"     # landward
refraction_sensitivity = 5
deposit_depth = [0.5, 0.25]     # m
flow_stress = 10                # Pa at the surface, ...
flow_stress_depth = 2           # m: ... decaying with depth

[[carbonatePlatform.factory]]
transport_fraction = 0.5        # share of what it makes that is carried
grain_size = 0.0005             # m: with repose_angle, the threshold
```

carries half of what each factory makes landward where the waves entrain
it (here water under about 1.8 m), over the deeper water,
along paths that Snell's law bends towards the shallows, and lays it
where the water is shallower than about 0.5 m (Burgess et al. 2001; Xi
and Burgess 2022): islands nucleate and prograde across the platform,
and the order test of the section at the centre finds the facies
ordered. `grain_size` and `repose_angle` give the entrainment threshold
of Warrlich et al. (2002), `flow_stress` the stress of the flow; without
`grain_size` all of the share is carried, from any depth.

**Downslope transport. Example 100_downslope_carried_facies:**

```toml
[carbonatePlatform]
downslope_transport = true  # the steepest-slope flows of CarboCATLite
downslope_keep = 0.5        # laid where the slope is gentle
downslope_stop = 0.01       # m: thinner flows are laid

[[carbonatePlatform.factory]]
transport_fraction = 0.75   # share of what it makes that flows
transported_sediment = 4    # class the flows lay
transport_gradient = 0.03   # m/m: the flow goes on down a steeper slope
start_drop = 0.03           # m: and starts where the drop is larger
carry_on_chance = 0.7       # chance it goes on whatever the slope
```

sends part of what each held node makes as one flow to its lowest
neighbour, which lays half of itself where the slope is gentle and all
of itself in a hollow, as the carried facies of the factory. Example
100 is Model Run 3 of Burgess (2013) with these flows, and the
statistics count each carried facies apart.

**Cross-platform transport. Example 101_current_swept_horst:**

```toml
[carbonatePlatform]
cross_platform_transport = true  # currents, suspension, bedload and
                                 #   gravity flows (Masiero et al. 2020)
flow_stress = 20             # Pa: the current, 20 tanh(e^(-w / 1000))
flow_stress_depth = 1000     # m
current_depth_limit = 10     # m: no current deeper
current_azimuth = 90         # degrees it goes to (90 = +x)
current_azimuth_spread = 22.5
suspension_grain_size = 0.00009  # m: finer grains go in suspension

[[carbonatePlatform.factory]]
transport_fraction = 0.4     # share of what it makes free to move
transported_sediment = 4     # class the transport lays
grain_size = 0.0005          # m: with repose_angle, the critical stress
repose_angle = 20            # degrees
```

entrains part of what each node makes where the current and the slope
together beat the critical stress of the grains. Fine grains drift with
the current and settle in still water, coarse grains roll along the
stress until it weakens, and where the slope stress wins the load runs
down the steepest path as a gravity flow (Lobyte3D) and spreads as a
lobe. Example 101 is Model run 1 of Masiero et al. (2020): a horst
platform that sheds its fine sediment into the leeward basin.
`shed_excess = true` also carries away what a bank at sea level makes
beyond its room, which is otherwise dropped (highstand shedding); the
log gives how much. `gravity_flow_thickness = 2` (m) divides thick loads
into flows of a realistic thickness; without it all that reaches a node
in a step goes as one flow.

**Platform trajectory and backstepping. Example
102_backstepping_isolated_platform:**

```toml
[carbonatePlatform]
platform_trajectory = true    # track the platform top each step
platform_top_rate = 0.1       # m/ka: the top is water shallower than
                              #   where the deepest factory makes this
covered_nodes = "recolonise"  # a producer buried by carried sediment
                              #   must re-establish
```

writes the number of connected platform-top areas and the area and
centroid of the largest to `carbonate_platform_top.csv` each step and
gives in the log the backstepping time BsT (fastest loss of the top),
distance BsD and metric BsM of Wang, Burgess and Rankey (2026). BsD is
our own measure: moves under one cell carry no direction, and when the
top moves in one direction BsD is its net move. Example 102 puts a
round isolated platform under 140 m/My of relative rise with half of
what each factory makes carried north: the south margin breaks into
pinnacles, a carried apron builds the north flank, and the top shrinks
from 36 to 4.5 km2 as it moves 1.9 km downcurrent.

**Rubble, tidal reworking and abandonment. Example
103_reef_rubble_ramp:**

```toml
[carbonatePlatform]
reworked_above_sea = 1         # m: breakdown and transport reach high water

[[carbonatePlatform.factory]]
name = "reef"
breaks_down_to = "rubble"      # what breaks down from it joins the rubble
abandon_below = 0.05           # m/ka: a wet node whose community would
                               #   make less empties
```

A factory with `max_rate = 0` and `cellular = false` then holds only
what others shed. Abandonment judges what the community would make at
its depth (light, neighbours, mud, supply), not what the room to grow
let it lay, so a reef capped at sea level lives on, dry nodes are
left to `on_exposure` and nodes shallower than `shallowest_production`
stay. On the ramp of example 94 the reef makes 1.09
km3, sheds 0.53 km3 of rubble, and gives up its nodes deeper than about
5 m to the oligophotic factory.

**Mud, carbonate supply and soil. Example 104_mixed_shelf_lagoon:**

```toml
[carbonatePlatform]
supply_mixing = 10             # m2/s: mixing with the open sea
supply_yield = 1.5e-5          # m of sediment per m of open-sea water
open_sea_depth = 30            # m
soil_sediment = 5              # class exposed platform sediment becomes
soil_rate = 0.02               # m/ka
soil_depth = 1                 # m

[[carbonatePlatform.factory]]
clastic_tolerance = 0.5        # m/ka of mud at which it stops making
```

The clastic rate comes from SedArch's own processes (here the
hemipelagic rain of `[pelagic]`); carbonate that `[cementation]` turns
into its cemented class does not count as clastic. The supply is a steady budget: what
the factories make equals what mixing brings from the open sea, so a
lagoon far from the margin makes less (map CARB_SUPPLY). Soil alters
exposed platform sediment in place (map CARB_SOIL). In example 104 the
supply share falls from 1 at the margin to under 0.3 in the inner
lagoon and limits the platform more than the light does.

**Water quality. Example 111_turbid_bay_coral_limit:**

```toml
[[carbonatePlatform.factory]]
suspended_sediment_response = [[0, 1], [10, 1], [100, 0]]  # mg/L
temperature_response = [[18, 0], [20, 1], [30, 1], [34, 0]]  # degrees C
```

A factory's production is scaled by the water that `[paleoEnvironment]`
works out each step: suspended sediment, temperature, salinity and
nutrients, each by a table of [value, factor]. In example 111 the bay of
example 79 (six rivers with clay and sand) holds a coral factory that
makes less above 10 mg/L (Rogers 1990) and a ramp factory without a
limit. The corals stay in the clear water and on the horst; near the
river mouths the ramp takes their place.

**Solver, measured profiles and wave fields. Example
105_solver_wave_ramp:**

```toml
[carbonatePlatform]
transport_solver = "rk4"       # or "exact" (default), "euler"
transport_substeps = 0         # 0: by the Courant limit; n: n a step
loose_in_depth = true          # production sees the water above the
                               #   loose layer

[[carbonatePlatform.factory]]
profile = "table"
depth_table = [[0, 1], [2, 0.87], [4, 0.27], [8, 0.01], [15, 0]]
production_curve = [[0, 1], [400, 0.5], [500, 0.5], [500.001, 1]]
drift_fields = [[270, 6660, 0.0361], [0, 3330, 0.0361]]
```

By default the active layer moves by upwind fluxes and settles exactly
over each sub-step. "euler" and "rk4" step the whole rate instead, as
CarboKitten does; mass still closes, and a negative loose value (too few
sub-steps) is reported, not clipped. A depth table takes a measured
production profile directly (linear between the depths, flat beyond
them); a factory's own production curve sets windows or ramps in time;
further wave fields add their drifts to `drift_direction` as vectors.
Example 105 runs the ramp of example 94 with all of them.

**Couplings. Example 106_fault_block_couplings:** the carbonate
platform runs with the other processes in the same step; example 106
puts the factories of example 94 on a floor cut by an active normal
fault (`[[fault]]`), with `[compaction]` and `[flexure]`, and its four
variants (`variants/`) leave out each and all three. The hanging wall
subsides faster than its factories can follow once below the euphotic
zone and drowns; the footwall keeps up and its crest is lifted dry;
flexure deepens the hanging wall by 8 m; compaction changes least.

**Measured supply. Example 107_bahama_bank_supply:**

```toml
[carbonatePlatform]
supply_mixing = 207            # m2/s: water 200 days old 67 km in
supply_yield = 5.4e-05         # m of mud per m of open-sea water
open_sea_depth = 50            # m
```

The keys that were our own choices now have measured values: the supply
yield and mixing from the Bahama Bank water (Broecker and Takahashi
1966), the soil rate and depth from calcic soils (Machette 1985), the
abandon rate from platform accumulation (Schlager 1981); the clastic
tolerance has none (the coral limits are gross trap rates). The table is
in FILE_FORMATS.md section 4z2, and benchmark 55 recomputes it. Example
107 runs a strip of the bank west of Andros with those values only, and
three variants for their uncertainty: it lays 1.62 m of mud in 5 ka
(1.19-2.13 m in the variants) against the 1.5 m measured.

**Real rock. Example 108_luconia_measured_inputs:** the Central Luconia
platform of example 97 run with measured and Luconia inputs only (the
production, subsidence and background mud of Kosa et al. 2015, the sea
level of Morley et al. 2021), compared with the wells and seismic of
Henglai et al. (2024) and Zampetti et al. (2004). The thickness fits
(680 m against at least 650 m) and the top is exposed at the falls; the
platform neither backsteps nor drowns and its flanks are walls, because
the inputs leave out the higher local subsidence and any transport. With
the Haq (1987) eustasy the platform drowns at 14.86 Ma with 74 m laid.

**Real rock, fitted. Example 109_luconia_fitted_drowning:** example 108
from the observed start (the Base Carbonate high of Henglai et al. 2024),
with slope failure at the observed scar angles, a second 200 m/My of
subsidence from 12.5 Ma and one tuned value, the onset of a 15-fold rise
of the background clay (12.34 Ma), fitted to the middle of the observed
50-70 m argillaceous top (upper Zone 1). It passes 7 of the 8 fitted
measures (703 m at the well, drowned at 12.18 Ma under shale, a 62 m
argillaceous top) and the one held out (last exposure 310 ka before the
top); it misses the platform area (8 against about 30 km2). Three
measures from another platform of the province (Zampetti et al. 2003,
2004) are reported apart: flank dips of 17 degrees within its 12-17,
but not its 1.5 km slides or its low early relief. Without the clay rise the pulse still drowns the platform
on time (12.21 Ma) but leaves no argillaceous top. A N-S normal fault
beside the well can take the place of the pulse (variant
`fault_for_pulse`): with 100 m of throw over the 4 My (no throw is
measured on these platforms; the faults are seen to stop before the
top, so steady slip is an upper bound) and the onset refitted to
12.69 Ma it also passes 7 of 8 and 1 of 1, and its relief sheds
carbonate 1.4 km, within the slides of the other platform. On the same inputs
and scorecard, CarboKitten (v0.8.0) without transport, its default, passes 5 of
8 and 1 of 1 once its own drowning onset is tuned; with the transport of
its published example, and for CarboCATLite (v1.0.1), the score is 0 of
8. Neither has a basin-wide clay supply to make the argillaceous top.
The fit holds for 200 m cells: on 400 m cells the pulse run passes 6 of 8.

**Facies statistics. Example 96_keep_up_factory_statistics:**

```toml
[carbonatePlatform]
exposure_at = "end"   # dry nodes after the step's rise (as CarboCAT)
statistics = true     # facies statistics at the end of the log
```

gives the measures of Burgess (2013): the spatial entropy of the factory
map, stratigraphic completeness, the
progradation/aggradation ratio, the facies transition probabilities and
a Kolmogorov-Smirnov test of the unit thicknesses at one node against an
exponential, and the order of the units at that node (the Markov and
runs metrics of Burgess 2016 against 5000 shuffled successions);
`CARB_FACIES` maps the facies each step lays. Example 96 is
his Model Run 1 (constant eustasy) and matches his Table 3
(progradation/aggradation 0.2017 against 0.2026, completeness 0.53
against 0.55, non-exponential units).

**Platform to seismic. Example 99_luconia_platform_seismic:**

```toml
[carbonatePlatform.seismic]
section_row = 25      # the dip section through the platform
start_time = 500      # ka: what lies under it is the basement
water_depth = 100     # m of sea
overburden = 2000     # m of clastics over the platform top
frequency = 30        # Hz Ricker

[[carbonatePlatform.factory]]
textures_shallow = [0.7, 0.3, 0, 0, 0, 0]  # boundstone, grainstone,
textures_mid = [0.4, 0.3, 0.3, 0, 0, 0]    #   packstone, wackestone,
textures_deep = [0, 0, 0.5, 0.5, 0, 0]     #   mudstone, argillaceous
```

follows the CarboSeis workflow of Li and AlKawai (2026) on one section:
textures from the factory and the water depth of each step, compaction
by texture, meteoric and burial diagenesis, an inclusion model with
Gassmann brine, an earth model under water and clastics, and two
synthetic sections, convolution (level 1) and point-spread imaging with
a dip limit (level 2). It writes SEG-Y sections in time and depth
beside the result and a table by zone (interior, margin, slope, basin)
in the log and in `carbonate_zones.csv`. Example 99 is the Luconia
platform of example 97 taken to seismic and compared with the CarboSeis
base case. The other keys and their defaults: `docs/FILE_FORMATS.md`.

**Karst. Example 41_karst_cycle_platform:** a platform through
sea-level cycles.

```toml
[karst]  # dissolution when exposed
rate = 0.1  # m of soluble sediment dissolved per ka above the sea
soluble = [4]  # sediments that dissolve
cover = 0.5  # m of insoluble sediment that seals the surface
```

While the platform top is above the sea, the soluble carbonate
dissolves. Half a metre of insoluble cover protects it. The maps
`EXPOSURE_MAP` (ka above the sea in the step) and `KARST_MAP` (m
dissolved) show where.

**Cementation. Example 49_cemented_platform_top:**

```toml
[cementation]  # grains of SED4 become cemented SED5
from = [4]
to = [5]
marine_rate = 0.02  # part cemented per ka on the sea floor
marine_depth = 1  # m below the sea floor
marine_max_depth = 20  # m of water at most
meteoric_rate = 0.05  # part cemented per ka above the sea
meteoric_depth = 10  # m below the surface
```

Cemented grains are a separate sediment type with a very large diameter,
so they hardly move. Hardgrounds and exposed tops resist erosion, except by
`[[channel]]` rivers, which cut them like any layer.
`CEMENT_MAP` gives the cement of each step, and `CEMENT_FRACTION` the
cemented part of each step's deposit after the run.

**Try:**
- Example 10 (atoll on a sinking cone): change the subsidence rate and
  watch the atoll drown.
- Example 12 (pinnacle reefs): change the sea-level rise.
- Example 24 (reef cut by fan deltas): the clarity control.

### Producer communities

`[[growth]]` grows each sediment at a rate set by curves. Producer
communities (`[paleoEnvironment]`) go further: each community is a
population that grows towards what its environment allows, competes
with or helps the others, is harmed by lime mud and clastic input, and
dies back above sea level. Successions then come from the communities
themselves: in example 78 orbitolines settle the ramp first, corals take
over as it shoals and rudists with lime mud crowd both out at the top,
as in the Mola de Xert platform (Bitzer and Salas 2001). Give each
community its depth range, growth and crowding rates, production and
lime mud, and the interactions between them; FILE_FORMATS.md section 4w
has every key.

**Try:**
- Example 78: remove the interaction of the rudists on the corals and
  see the corals spread; raise the clay rain and watch the orbitolines
  start later.

### Environment fields

Give `[paleoEnvironment.water]` and the communities see the water
around them. Rivers (`[[paleoEnvironment.inflow]]`) push a steady flow
towards the open edges; their clay and sand spread with it and settle
where the flow is slow enough (`[paleoEnvironment.suspension]`). The
suspended load dims the light and harms the producers, and the river
water changes the salinity. In example 79 six rivers feed a bay with
the published inflows of the Vallès-Penedès Basin (Gratacós et al.
2009): clastic tongues build off the mouths, the suspended load falls
from 0.4 to 0.02 kg/m3 away from them, and the carbonate share of the
deposit rises from 14 % to 86 %, with reefs filling the horst far from
the rivers. FILE_FORMATS.md section 4x has every key.

**Try:**
- Example 79: halve the `sediment_supply` of the two eastern rivers and
  watch the carbonate reach the mouths; set the `suspended_harm` of the
  reef to 0 and see the reef spread into the clastic tongues.

### Wind-blown sediment

Give one or more `[[paleoEnvironment.wind]]` and the wind moves the
loose sand of dry ground downwind at its saturated flux, strips the
ground down to the water table and leaves the grains it cannot lift as
a lag, lays the sand in lakes and the sea, and lifts the silt as dust
that settles downwind as loess. In example 80 a west wind as strong as
that of the Peruvian barchan fields carries about 39 m3/m/a of sand
across an alluvial plain, strips it to the lake level under a granule
lag in 10 ka, fills most of a lake from its upwind shore and lays a
loess blanket beyond the sand. On grids of metres `dunes = "slabs"`
grows dunes with the slab model of Werner (1995). FILE_FORMATS.md
section 4y has every key.

**Try:**
- Example 80: halve `time_share` (0.035): the lake fills as far (84 %),
  because the sand of the plain, not the wind, sets the limit; set
  `water_table_height = 1` and the plain stays damp 1 m above the lake,
  and only 60 % of the lake fills.
- Example 84: set `critical_fetch = 0` and the beach is lowered as much
  next to the swash line as farther up.

### Environment classes

`[paleoEnvironment.classes]` names the environment of every node in
every step (`ENV_CLASS`): alluvial, aeolian dune, sand sheet, loess,
lake, lagoon, shoreface, reef, inner, mid and outer ramp, slope and
basin. The ramp zones follow the fair-weather and storm wave bases
(Burchette and Wright 1992), given as depths, wave periods or a
setting with the effective wave bases of Immenhauser (2009). The class
stays with the layer, so `[[facies]]` can use it (`environments`) and
the wells get an `ENV_CLASS` curve. In examples 81 and 82 the same
half-graben runs with and without clastic rivers: within 5 km of the
mouths the fan deltas cut the reef from 93 % to 24 % of the node-steps
and the carbonate from 100 % to 31 %. In example 83 the Mola de Xert
ramp zones sit on the 8 and 30 m wave bases, the corals 80 % in reef
and the rudists 97 % in the inner ramp. Examples 84-86 class beach-fed
dunes, sand sheets at the water table and loess downwind of a lake.
FILE_FORMATS.md section 4z has every key.

**Try:**
- Example 83: use `wave_setting = "ocean_margin"` (30 and 150 m) and
  the gentle sea floor down to 150 m becomes mid ramp (the classes
  only read the run, so the deposit stays the same).

## 10. Pelagic rain and organic matter

**Pelagic rain.** `[pelagic]` adds a background rain from the water
column:
- `rate`: pelagic rain everywhere (m/ka);
- `hemipelagic`: rain at the shore, fading offshore over `shore_length`.

Both ramp up from `min_depth` to `full_depth` of water. Carbonate
(`carbonate`) dissolves increasingly below the `lysocline` and
completely below the `ccd`.

**Example 43_pelagic_drape_ccd:**

```toml
[pelagic]
rate = 0.03  # m/ka
composition = [0, 0.2, 0.8]
hemipelagic = 0.3  # m/ka at the shore
hemipelagic_composition = [0, 1, 0]
shore_length = 2500  # m
min_depth = 20
full_depth = 100
carbonate = [3]
lysocline = 900
ccd = 1400
```

The drape thins away from the shore. Below 1400 m it has no carbonate,
and starved deep floors carry condensed sections. Here the sediment
types are a sand, a clay and an ooze (example 43's `[sediments]`).

**Organic matter. Example 44_silled_basin_source_rock:**

```toml
[organic]
productivity = 250  # gC/m2/a
stagnant_depth = 100  # m of water trapped below the sill: anoxic
```

The TOC of each step's deposit follows from:
- the surface productivity and the flux that reaches the sea floor;
- the sedimentation rate (fast burial preserves more);
- the bottom-water oxygen.

Water more than `stagnant_depth` below the sill of a closed basin holds
no oxygen. An oxygen-minimum zone can be given with `omz_top` and
`omz_bottom`. The maps are `TOC_MAP` (wt %) and `OXYGEN_MAP` (0–1). The
silled basin floor becomes a source rock, while the open slope stays
lean.

**Try:**
- Remove `stagnant_depth` and compare the TOC.
- Raise `productivity`.

## 11. Eroding land: stream power, hillslopes and bedrock

**Stream power.** `[stream_power]` cuts valleys into rising ground. Rain
(`runoff`) falls on all the land and gathers into rivers. They erode the
bed at a rate of `erodibility` · Q^m · S^n (Q discharge, S slope), and
carry the debris (up to `transport` capacity) to fans, lakes and the
sea. Orographic rain can be added:
- `rain_gradient`: more rain with height;
- `wind_azimuth` and `windward_factor`: more rain on slopes facing the
  wind.

**Hillslope diffusion.** `[hillslope]` moves soil down the slopes of the
land, linearly, or non-linearly up to `critical_slope`.

**Example 36_orographic_range_rain:** a thrust lifts a range (chapter
19), which rivers and soil creep wear down:

```toml
[stream_power]
erodibility = 100
m = 0.5
n = 1
runoff = 0.6  # m/a
transport = 1e+08
sediment_erodibility = 2  # deposits erode twice as fast
rain_gradient = 1  # rain doubles every km of height
wind_azimuth = 90  # wind from the east (the sea)
windward_factor = 20

[hillslope]
diffusivity = 20  # m2/ka
critical_slope = 0.6

[maps]
erosion = true
```

The windward (eastern) flank gets more rain, is dissected more deeply
and sheds more sediment than the lee. `EROSION` and `EXHUMATION` show
where the range lost the most.

**Bedrock units. Example 47_cuesta_scarp_retreat:** the rock under the
deposits is split into units, each with its own erodibility and the
sediment it sheds:

```toml
[[bedrock_unit]]  # upper shale: weak
base = "examples/47_cuesta_scarp_retreat/maps/shale_top.grid"
erodibility = 4  # x [stream_power] erodibility
fractions = [0, 0.1, 0.9]
[[bedrock_unit]]  # upper sandstone: hard
base = "examples/47_cuesta_scarp_retreat/maps/sand_upper.grid"
erodibility = 0.15
fractions = [0.1, 0.8, 0.1]
# ... two more units
```

A unit's `base` is its lower surface in the frame of the rock (m), a
number or a map. A unit lies between its base and the base of the unit
listed above it. As the upland rises and erodes:
- hard sandstones hold scarps (cuestas);
- weak shales are stripped from in front of them;
- the scarps retreat down dip.

`BEDROCK_UNIT_MAP` is the geological map of the outcrop.

Where the rivers cut through the deposits into a unit, they cut the deposits
first and the rock then at its own rate. `erodibility = 0` is a rock that
rivers, turbidity currents and tsunami and storm events do not cut: they
take only what lies on it. Sheet flow, floods, hillslopes, slope failure,
tides, waves and wind still wear it (FILE_FORMATS 4l).

**Try:**
- Set every `erodibility` to 1: the cuestas vanish.
- `windward_factor = 1` in example 36 for even rain.

**Landform dynamics.** `[landformDynamics]` is the alternative to
`[stream_power]` and `[hillslope]` for whole source-to-sink margins: one
drainage network carries rivers from the uplands to the coast, the load
they bring to the sea moves down the sea floor in passes, and creep smooths
land and sea floor. It needs no sea-level-driven dispersion to build a
delta or a shelf: the shelf grows where the rivers lay their load.

```toml
[landformDynamics]
rain = 2          # m/a
substeps = 10

[landformDynamics.rivers]
erodibility = 2e-7
floodplain_slope = 0.001
floodplain_share = 0.25

[landformDynamics.offshore]
passes = 5
pass_share = 0.4
spreading_diffusivity = 10000

[landformDynamics.creep]
land_diffusivity = 10
seafloor_diffusivity = 50
```

The maps `LD_DISCHARGE`, `LD_EROSION` and `LD_DEPOSITION` show where water
runs, where the land is cut and where the load is laid down. All the keys
are in the file-formats guide, section 4u. Example 61 (upland river
margin) is a small source-to-shelf run; the case study
`case_studies/ding2019_margin` is a 30 Myr passive margin built this way.

Rain can change through time and over the land:
`[[landformDynamics.rain_period]]` tables give a rain rate or a rain map
for a period (`start`, `end` in ka), `rain_per_km` makes the uplands
wetter (or drier), and `rain_exponent` lets the rain also raise the
erodibility. A wet period cuts the valleys faster and sends a pulse of
sediment to the shelf.

`[landformDynamics.orographic]` works the rain out from the land surface
itself, for a steady moist wind (the linear model of Smith and Barstad
2004): the rain falls on the windward flank, a little upwind of the
slope, and drifts some way over the crest; descent on the lee dries the
air and leaves a rain shadow. As the range grows or wears down, the rain
follows it. Example 67 (orographic rain shadow) shows a range with a wet
windward and a dry lee flank; the map `LD_RAIN` gives the rain of each
step.

The rivers erode by the stream-power law unless `law` in
`[landformDynamics.rivers]` chooses a law in which the load matters:
`"capacity"` (transport-limited rivers), `"linear_decline"` and
`"parabolic"` (the load uses up the stream's power, or is both its tools
and its cover), `"abrasion"` and `"cover"` (wear by the bed load in a
channel of width W = Kw (P A)^c) and `"saltation"` (saltation-abrasion).
Examples 68-74 run the same uplifting block under each law: the steady
laws match their published steady-state slopes, while the tools laws
leave high channel heads that only creep feeds. `[[bedrock_unit]]` sets
rock types whose erodibility multiplies the rivers'; `active_layer` lets
the rock show through thin debris (example 75).

Two options deal with steep ground and dense river loads.
- `limit_slope` in `[landformDynamics.creep]` makes creep non-linear
  (Roering et al. 1999): the flux grows sharply as the slope nears this
  critical gradient, so hillslopes are rounded at the divides and nearly
  planar below, and never much steeper than the limit. Example 76
  (non-linear creep ridge) matches the published steady state within
  about 1 %.
- `plunging_concentration` in `[landformDynamics.offshore]` lets rivers
  whose load is dense enough plunge at the coast: the load runs down the
  sea floor, past the shelf and the slope (steeper than `bypass_slope`),
  and is laid at the foot of the slope as an apron. `[slope_failure]`
  (chapter 12) runs alongside and lets the slope fail. Example 77
  (canyon-fed slope apron) compares the apron with and without plunging.
  Use enough `substeps`: each lays its plunging load in one place.

**High-energy events.** `[highEnergyEvents]` lays the deposits of rare,
short events in the run: tsunamis and storm surges carry sand from the
shoreface over the land, and `[[highEnergyEvents.flood]]` sends an extreme
or outburst flood down a valley. Each grain class of a coastal event settles
along the way at its own rate, so the sheet thins landward and ends before
the run-up limit; a flood cuts where it enters and builds a fan where it
slows.

```toml
[highEnergyEvents]
event_times = [0.5, 1.5, 2.5]   # ka
shore_flow_depth = 4.85         # m
froude_number = 0.9
inundation_distance = 580       # m, run-up distance
runup_height = 4.85             # m, run-up height
source_depth = 30               # m
source_thickness = 0.012        # m per event
```

The maps `HEE_DEPOSIT`, `HEE_EROSION`, `HEE_FLOW_DEPTH` and `HEE_SPEED`
show each step's events. `python -m sedarch.highEnergyEvents in.toml` works
backwards from field data: boulder sizes, sand sheets and grain sizes give
flow speeds and depths. All the keys are in the file-formats guide,
section 4v. Examples 62 (tsunami sand sheet), 63 (outburst flood fan), 64
(storm washover reworking) and 65 (sensitivity ensemble).

## 12. Slope failure

**What it does.** `[slope_failure]` acts where the ground is steeper
than the `critical_angle` of its sediment:
- the slope fails, and the material runs out as a debris flow until the
  ground is gentler than `runout_angle`;
- grains finer than `fine_diameter` run on as turbidity currents to
  `turbidite_angle`.

The angles are those of the steepness of the ground in any direction, not
only along the grid lines.

**Example 40_fan_delta_collapse:** the fan delta of the Meganitis river
(Gulf of Corinth, Greece) builds into 350 m of water for 6000 years. One
step is 50 years and holds one strong earthquake, so the critical angles
are those of shaken ground, gentler than at rest (35, 30 and 25 degrees):

```toml
[slope_failure]
critical_angle = [14.2, 9.2, 15.2]  # degrees, per sediment
runout_angle = 2
fine_diameter = 0.05  # mm
turbidite_angle = 0.3
failure_depth = 5  # m
```

The delta front fails in every step. `SLOPE_FAILURE_MAP` shows the scars
(negative) and the lobes (positive) of each step. The program has no
earthquakes of its own: they are in the angles and in the length of the step.

**Try:**
- The angles without an earthquake, `[35, 30, 25]`: a steeper front.
- `submarine_only = true` to keep the land intact: the last cell of land
  then stays as a cliff over the failing front.
- `bedrock = true` to let the basement fail too.
- `failure_depth = 0` to take the critical angle from the top layer
  instead of the top 5 m of the column: a thin mud drape then sets the
  angle of a sandy or cemented slope.

## 13. Compaction and backstripping

**Compaction.** `[compaction]` gives each sediment a surface porosity
and a decay length (φ = φ0 · e^(−z/c)). Buried layers thin as they go
deeper. The surfaces above them sink, and the result records by how
much (`HORIZON_SHIFT`).

**Example 25_compacting_mud_delta:**

```toml
[[tectonics]]
factor = -0.3  # m/ka x map: basinward subsidence
map = "examples/25_compacting_mud_delta/maps/subsidence.grid"

[compaction]
porosity = [0.35, 0.45, 0.75]  # at the surface
decay_length = [2000, 1500, 300]  # m
```

The muddy delta loses thickness as it is buried, most where it is
thickest, and makes room for more sediment. Compare a run with
`--set "compaction.porosity=[0,0,0]"` (no compaction).

**Backstripping. Example 46_backstripped_shelf_margin:**

```toml
[flexure]
elastic_thickness = 0  # local (Airy) isostasy
sediment_density = 1600
[compaction]
porosity = [0.45, 0.55, 0.75]
decay_length = [2000, 1000, 300]
[backstrip]
grain_density = 2650
mantle_density = 3300
water_density = 1030
```

After the run, the deposits of each step are decompacted and replaced
by water. This gives:
- `BACKSTRIP_THICKNESS`: the decompacted thickness of each step;
- `BACKSTRIP_SUBSIDENCE`: the tectonic subsidence through time.

The example's `NOTE.md` compares the recovered tectonic subsidence with
the water-loaded subsidence the run was given (1.45 times its subsidence
map).

## 14. Sea level

`[time] sealevel_curve` is the sea level against time. Every process
that depends on depth follows it: dispersion through its `level_curve`,
waves, growth, karst, pelagic rain and tides. A process uses in each
(sub-)step the mean level over it, from the area under the straight
pieces of the curve, so a high or low stand inside a step counts; the
layer records the level at the end of the step.

| Example | Sea level | What forms |
|---|---|---|
| 18_falling_stage_wedge | steady fall of 70 m | forced regression: downstepping, attached shoreface wedges |
| 19_drowning_shoreline | rise | transgression: backstepping shoreline, ravinement |
| 20_cyclothem_stack | repeated cycles | stacked regressive–transgressive cycles |
| 21_incised_valley_fill | rise of 120 m, then a stand | the Gironde valley, given as it was at the lowstand, floods and fills from its head |

```toml
sealevel_curve = { include = "examples/18_falling_stage_wedge/curves/sealevel.toml" }
# curve = [[0, 0], [100, -70]]
```

**Look at:**
- the `wheeler` tool of SedArchPostPro (chapter 23) draws the Wheeler
  (time–distance) diagram and the systems tracts along a section;
- `[sequence]` names the tracts in the run itself and measures dip
  sections and points every step (trajectory classes, dA and dS, Wheeler
  data; chapter 26).

---

# Part III: Structural regimes

## 15. Faults: the common ideas

Every `[[fault]]` is a kinematic fault. Its key settings are:
- `trace`: the line where the fault meets the surface;
- `type`: normal, reverse, dextral, sinistral, or any `rake`;
- `dip`: the dip in degrees;
- `hw_side`: the hanging-wall side;
- `factor`: the slip rate, in m/ka on the fault plane.

Each step its displacement is added to the tectonic uplift.

- **Hanging-wall side.** `hw_side = 1` puts the hanging wall to the
  right of the trace, looking from its first point to its last.
  - A trace drawn south to north with `hw_side = 1` has its hanging wall
    in the east.
  - A trace drawn north to south with `hw_side = 1` has it in the west.
- **Across the fault.** The motion decays with distance:
  - `hw_decay` and `fw_decay` are the decay distances;
  - `fw_ratio` is the footwall motion as a share of the hanging-wall
    motion (negative: the footwall does not move).
- **Along the fault.** The motion tapers to zero at the tips:
  `taper = "elliptical"`, `"bell"`, or `"none"` for a fault that runs
  off the grid.
- **Profile.** `profile` changes the shape across the fault (listric,
  trishear, elastic, fault-bend, detachment fold); see the chapters
  below.
- **Through time.** `time_curve` changes the slip rate through time. A
  curve that is 0 and then 1 starts a fault late.
- **Horizontal motion.** With `lateral = true` the sediment columns also
  move horizontally with the blocks (strike-slip offset, thrust sheets).
- **When faults move.**
  - `[structure] order = "start"` moves the faults before the transport
    of each step, so sediment answers the new relief in the same step.
  - `substeps` splits each step into several moves, for fast faults.

`FAULT_THROW` (m) is written with each step.
The `sedfault` tool of SedArchPostPro (chapter 23) draws, along each
fault:
- the throw and the throw rate;
- the growth strata (expansion index).

## 16. Vertical tectonics from maps

The simplest structure is a map of uplift (positive) or subsidence
(negative), times `factor` (m/ka) and a `time_curve`:

```toml
[[tectonics]]
factor = -0.3  # m/ka x map: basinward subsidence
map = "examples/25_compacting_mud_delta/maps/subsidence.grid"
```

Over a step the uplift is the exact integral of `factor` × `map` ×
`time_curve` (linear between its points), so it does not depend on the
length of the steps. Several groups add up, and they combine with faults. Example 16 uses a
`[[tectonics]]` map for the flexural subsidence in front of a thrust.
Example 47 uses one for the uplift of an eroding upland. `TECTONICS`
in the result is the total so far.

## 17. Extension

**Half-graben. Example 15_halfgraben_lake:**

```toml
[[fault]]  # East Bear Lake fault
factor = 0.6172  # m/ka along the fault: 0.58 vertical
type = "normal"
dip = 70
hw_side = -1  # hanging wall west of the trace
profile = "inclined_shear"  # a fault that flattens down
detachment_depth = 9000  # m
fw_decay = 3000
fw_ratio = 0.2
taper = "none"
trace = [[12250, 1642], [13400, 12206], [15000, 19434], [15450, 33000]]
```

The west side tilts toward the fault and the east side rises a little. How far
west the sinking reaches follows from the dip and from the depth at which the
fault flattens. Mud fills the lake, thickest near the fault.

**Relay ramp and fault linkage. Example 26_relay_ramp_rift:** two
overlapping faults make a relay ramp between them.

```toml
[structure]
order = "start"
substeps = 2

[[fault]]  # western fault: links to the eastern one
factor = 1
type = "normal"
dip = 60
hw_side = 1
link_to = 2
link_threshold = 40  # m of slip: links at 40 ka
time_curve = [[0, 1], [40, 1], [40.5, 1.6], [100, 1.6]]  # faster once linked
trace = [[5000, 500], [5000, 6500]]
# (hw_decay, fw_decay, fw_ratio, taper as above)

[[fault]]  # eastern fault
factor = 1
type = "normal"
dip = 60
hw_side = 1
trace = [[7000, 4000], [7000, 9500]]
```

Once the western fault has slipped 40 m, it breaks across the ramp and
joins the eastern one, and the longer fault slips faster. A river
enters through the ramp. The log gives the time of the link.
`sedfault` shows the throw profile change from two peaks to one.

**Listric fault and rollover. Example 29_listric_rollover_delta:**

```toml
[[fault]]  # listric growth fault
factor = 1.5
type = "normal"
dip = 60
hw_side = 1
fw_ratio = 0.1
taper = "none"
profile = "inclined_shear"
detachment_depth = 3000
shear_angle = 60  # antithetic shear, from horizontal
trace = [[6000, -1000], [6000, 11000]]
```

The fault flattens into a detachment at 3 km. The hanging wall collapses
along antithetic shear lines into a rollover, and a delta thickens over
it (growth strata).

**Footwall uplift. Example 31_footwall_uplift_gulf:** `profile =
"elastic"`, with the fault cutting from the surface to `bottom_depth =
10000` m in an elastic half-space. The footwall rises and the hanging
wall sinks as computed for a dislocation in an elastic half-space, so
the uplifted footwall sheds fans into the gulf.

**Linked faults, long run. Example 55** is a relay rift with flexure and
compaction, run in four restartable parts (chapter 28).

**Try:**
- `[structure] order = "end"` against `"start"` in example 26.
- Raise `hw_decay` for a broader hanging-wall syncline.
- `fw_ratio = -1` for a fixed footwall.

## 18. Strike-slip

**Releasing bend. Example 17_releasing_bend_trough:**

```toml
[[fault]]
factor = 10.49  # m/ka
type = "sinistral"
dip = 60
strike = 65  # direction of the motion
hw_decay = 1500
fw_decay = 1500
taper = "none"
lateral = true
trace = [[3757, 4116], [16791, 10983], [22878, 14573], [26969, 16559]]
```

(The example has more points.) Where the trace turns away from the
direction of the motion, `strike`, so that the two sides part, a pull-apart
trough sinks at the bend. At a bend the other way the ground would rise.

The size of the trough does not depend on the number of points in `trace`.
It does depend on `dip`, `hw_decay` and `fw_decay`, which here shape the
trough and are not measured values: the rule is geometry (the drop of a
keystone between two facing faults), not a published law. For a published
one use `profile = "elastic"` (Okada 1985).

**Offset of the deposits. Example 28_offset_fan_belt:**

```toml
[[fault]]
factor = 20  # m/ka
type = "dextral"
dip = 80
hw_side = 1
taper = "none"
lateral = true
lateral_decay = 0  # rigid blocks
trace = [[4500, -1000], [4500, 11000]]
```

With `lateral = true` the columns themselves move with the blocks. Fans
built against the fault are carried away from their feeders, and new
ones grow, so a belt of offset fans forms. `HORIZON_DX` and
`HORIZON_DY` record the lateral motion of each layer. At a bend that opens,
the layers pulled apart get thinner; at one that closes, they get thicker.
Along a straight line they keep their thickness, whatever its direction.
No sediment is made or lost, except over the edges of the grid (see the
balance of the lateral motion in the log).

**Horizontal motion. Example 87_strike_slip_offset_drainage:**

```toml
[[horizontal_motion]]  # the north block, 34 m/ka east
start = 0  # ka
end = 10  # ka
east = "examples/87_strike_slip_offset_drainage/maps/motion_east.grid"  # m over the window
```

`[[horizontal_motion]]` moves the ground by a map (or one number) of
metres east and north over a time window, with no fault geometry. The
columns move whole and keep their thickness. Here the north half of a
gullied slope moves 340 m east in 10 ka, the late Holocene rate of the
San Andreas fault at Wallace Creek (Sieh and Jahns 1984). The gullies
north of the fault are offset 340 m. They first drain down their offset
lower reaches, then end in pits against the shutter ridges, and from
about 4 ka they cut straight across the fault. Where motion converges,
the overridden columns leave the record (the `lateral motion` budget).

## 19. Compression: thrusts and folds

**Thrust front and foreland. Example 16_thrustfront_wedge:** a reverse
fault (`dip = 30`, `fw_ratio = -1`, so the foreland stays put). It is
combined with a `[[tectonics]]` map of flexural subsidence in front of
it. A clastic wedge thickens toward the thrust front.

**Fault-propagation fold (trishear). Example 30_blind_thrust_fold:**

```toml
[[fault]]  # blind thrust
factor = 2
type = "reverse"
dip = 30
hw_side = 1
fw_ratio = -1
taper = "elliptical"
profile = "trishear"
tip_depth = 1200  # m below the surface
trishear_angle = 60
propagation = 2
trace = [[9000, 10500], [9000, -500]]
```

The fault does not reach the surface, and the ground above its tip folds
over a triangular shear zone. With `propagation = 2` the tip climbs 2 m
for every metre of slip, so the fold tightens and the fault approaches
the surface. Rivers deflect around the growing anticline.

**Folding the buried layers. Example 38_trishear_folded_layers:** the
same kind of fold, but with

```toml
[structure]
fold_layers = true
fold_depth_step = 10  # m
```

every buried layer moves by the displacement at its own depth. A
carbonate platform built before the fault starts (at 150 ka) is folded
as a whole: limbs dip more than the growth strata above them.
`python examples/structure_analysis.py 38_trishear_folded_layers` gives
the limb dips along a row.

**Fault-bend fold and piggy-back basin. Example 32_fault_bend_piggyback:**

```toml
[[fault]]
factor = 8
type = "reverse"
dip = 25
hw_side = 1
taper = "none"
profile = "fault_bend"
detachment_depth = 2000  # lower flat
flat_depth = 400  # upper flat under the foreland
lateral = true  # the sheet carries its columns
lateral_decay = 0
trace = [[6000, 10500], [6000, -500]]
```

The thrust sheet rides from the lower flat up the ramp onto the upper
flat. It carries a basin on its back, which fills while it moves.

**Detachment fold. Example 33_detachment_fold_growth:** `profile =
"detachment_fold"` with `detachment_depth = 1500` and `fold_width = 3000`
m. A symmetric fold over a weak layer forms, with growth strata thinning
onto its crest.

**Thrust sequences. Examples 37 and 39.**

`[thrust_sequence]` makes one of several faults slip at a time.

Example 37 is a critical-taper wedge:

```toml
[thrust_sequence]
faults = [1, 2, 3]  # hinterland to foreland
rule = "taper"
critical_taper = 3  # degrees
```

The front thrust is active while the wedge is steeper than its critical
taper. Erosion or sedimentation that lowers the taper brings the thrust
in the hinterland back into action (out of sequence).

Example 39 stacks the thrust sheets:

```toml
[thrust_sequence]
faults = [1, 2]
rule = "slip"
slip = 600  # m on each before the next
[structure]
stack_thrusts = true
```

Each sheet slips 600 m, then the next one in front of it takes over
(forward-breaking). With `stack_thrusts = true` (and `lateral` faults)
each sheet is carried over its footwall, and the sediment it buries is
summed in `FAULT_BURIED`. The stratigraphy is then repeated in the
wells.

**Thrust load and foredeep. Example 35_thrust_load_foredeep:** the
thrust sheet itself loads an elastic plate (chapter 20):

```toml
[flexure]
elastic_thickness = 500
tectonic_density = 2600  # the thrust sheet loads the plate
```

A foredeep sinks in front of the range and fills.

**Range and foreland. Example 34** adds stream-power erosion of the
range, and **example 36** orographic rain (chapter 11).

## 20. Flexure and thermal subsidence

**Flexure.** `[flexure]` bends an elastic plate of thickness
`elastic_thickness` (Te, m) under the changing load. The load is the
sediment, the water and, with `tectonic_density` above 0, the uplift of
thrusts and folds. `elastic_thickness = 0` gives local (Airy) isostasy.
`FLEX_DEFLECTION` is the deflection (m, positive down).

**Thermal subsidence. Example 27_flexural_sag_delta:**

```toml
[flexure]
elastic_thickness = 1000  # flexural parameter about 5 km
sediment_density = 2300

[thermal]
beta = "examples/27_flexural_sag_delta/maps/beta.grid"  # stretching factor
rift_end = -2000  # ka: stretching ended 2 Myr before the start
time_constant = 62800  # ka
```

A stretched basin cools and sinks, fastest where `beta` is highest. The
delta that fills it loads the plate and deepens the sag further.
`THERMAL_SUBS` is the thermal part.

**Try:**
- `elastic_thickness = 0`: the load is compensated right under itself.
- `elastic_thickness = 5000`: the plate spreads the load widely.

**General plate. Example 88_migrating_flexural_foredeep:**

```toml
[flexure]
elastic_thickness = 25000  # m (D = 1e23 N m)
south_edge = "broken"  # free sides: a cross-section
north_edge = "broken"
update_interval = 100  # ka
```

A thrust belt moves 200 km east over its foreland in 20 Ma
(`[[horizontal_motion]]` windows west of an advancing front). The
foredeep and its forebulge travel with it, within 1.4 % of the 2-D
plate solution. The plate carries only the change of load since the
start, so the ground is first lowered by the bend under the starting
belt; without it the ground the belt leaves would rise into a false
second ridge:

```toml
[[tectonics]]  # the bend of the plate under the starting belt
factor = 1
map = "examples/88_migrating_flexural_foredeep/maps/start_bend.grid"  # m, < 0: down
time_curve = [[0, 2], [1, 0]]  # adds up to 1 x map in 1 ka
```

Other keys of the general plate:
- `elastic_thickness` as a map: Te varies from node to node.
- `plate_age` (Ma) instead of `elastic_thickness`: Te is the depth of
  the 450 °C isotherm of a cooling plate, about 32 km at 80 Ma. It grows
  as the plate ages, and each load keeps the plate of its time.
- `west_edge`, `east_edge`, `south_edge`, `north_edge`: `"open"`
  (default), `"broken"` (a free end, which bends twice as far) or
  `"fixed"` (no deflection).
- `plate_spacing` (m) and `update_interval` (ka).

FILE_FORMATS.md, sections 4b and 4b2, gives the details.

## 21. Salt

**Example 45_salt_withdrawal_minibasins:**

```toml
[salt]
thickness = "examples/45_salt_withdrawal_minibasins/maps/salt.grid"  # m
roof = "examples/45_salt_withdrawal_minibasins/maps/roof.grid"  # m of overburden at the start
viscosity = 1e+17  # Pa s
load_spread = 500  # m
salt_density = 2200
overburden_density = 2300
```

A viscous salt layer lies under the model. Where the delta loads it, it
flows away toward thin roofs:
- minibasins sink under the depocentres;
- salt rises in walls and diapirs between them.

`SALT_THICKNESS` and `SALT_ROOF` are written every step. `load_spread`
smooths the head over the strength of the overburden. Set it too small
and the salt collapses into single-node diapirs.

**Try:** a lower `viscosity` gives faster withdrawal and deeper
minibasins.

## 22. Starting from an interpretation

**Example 59_imported_fault_interpretation** builds a half-graben on a
UTM grid from interpretation exports:

```toml
[grid]
cellside = 100
xorigin = 612000  # m (UTM) of node (0, 0)
yorigin = 4210000
rotation = 20  # degrees clockwise

[[bedrock_unit]]  # soft pre-rift cover
base = { file = "examples/59_imported_fault_interpretation/interpretation/cover_base_depth.xyz", z_factor = -1 }
erodibility = 4
fractions = [0, 0.2, 0.8]

[[fault]]  # border fault
factor = 0.6
type = "normal"
trace = { file = "examples/59_imported_fault_interpretation/interpretation/faults.csv", name = "F1" }
# ...
[[fault]]  # from fault sticks
trace = { file = "examples/59_imported_fault_interpretation/interpretation/fault_sticks.xyz", name = 1 }
```

- Fault traces come from a CSV of named lines or from fault sticks (a
  stick number). They are given in world coordinates and turned into
  model coordinates by `[grid]`.
- A depth horizon (`z_factor = -1`: positive down) is resampled on the
  grid as the base of a bedrock unit.
- The bathymetry can be imported the same way.

§3 lists the formats.

---

# Part IV: Results and workflow

## 23. Reading the results

A result (`.grid` text or `.gridb` binary) holds:
- the grid;
- the initial state;
- for every step: the time, the sea level, the surface (`SURFACE_P<n>`),
  the composition of the step (`SED1`, ...) and the maps of the
  processes that ran (§5).

The tools in `examples/` read results; each takes an example name or a
result file:

| Script | Gives |
|---|---|
| `check_examples.py` | measures and `summary.png`: surfaces, thickness, composition, two sections; extra figures for the features a run uses (facies, provenance, budget, sequence, ...) |
| `structure_analysis.py` | limb dips, throw, exhumation and buried strips along a west–east row: `structure_analysis.py 38_trishear_folded_layers` |
| `run_examples.py` | runs several examples at a time (`-j 2`) |

`python sedarch_check.py <result.gridb> --png summary.png` gives the
measures and summary figure of any result. The GUI shows the same in its
**Check** and **Visualize** tabs.

Two more tools are in SedArchPostPro (the `SedArchPostPro_v1` folder
beside this one). Run them from that folder:

| Tool | Gives |
|---|---|
| `wheeler` | Wheeler diagram, shoreline trajectory, systems tracts and key surfaces along a section: `python -m sedarchpostpro wheeler <result.gridb> <out> [x0 y0 x1 y1]` |
| `sedfault` | throw, throw rate and growth strata along each fault, with the traces read from the run file: `python -m sedarchpostpro sedfault <result.gridb> <run.toml> <out>` |

For 3-D viewing, export to ParaView (chapter 24): `.pvd` files step
through the model as it grows.

The **log** of a run ends with:
- the time taken;
- the sediment budget (how much each process raised and lowered the
  surface);
- the stability table (chapter 28);
- the tables of the features in use: grain-class budget, provenance
  volumes, systems tracts.

Keep it: `python -m sedarch run.toml > run.log 2>&1`. The GUI shows it
in the log panel of the **Run** tab.

## 24. Export to other programs

`export` lists files written after the run, by extension:

| Extension | For |
|---|---|
| `.pvd` (+ `.vts` per step) | ParaView time series; `export_every = n` keeps every n-th step |
| `.vts` | one ParaView file of the final state |
| `.nc` | NetCDF with all steps |
| `.grdecl` | Eclipse corner-point grid of the final layers: porosity, facies, net, provenance (Petrel, ResInsight, OPM) |
| `.zmap`, `.cps` | ZMAP+ and CPS-3 grids of the horizons |
| `.csv`, `.xyz` | tables of the layers and horizons |

**Example 57_deltaic_reservoir_export:**

```toml
export = [
  "examples/57_deltaic_reservoir_export/output/model.grdecl",
  "examples/57_deltaic_reservoir_export/output/model.zmap",
  "examples/57_deltaic_reservoir_export/output/model.cps",
  "examples/57_deltaic_reservoir_export/output/model.csv",
  "examples/57_deltaic_reservoir_export/output/model.xyz",
]
```

With `[[facies]]`, `[provenance]` and `[compaction]` in the run, the
corner-point grid carries facies, net, source and porosity. §6 gives the
details: the layers that are merged, pinch-outs, and coordinates.

The horizons are exported where they lie at the end of the run, with the
uplift and subsidence of tectonics, faults, flexure, thermal subsidence
and salt (`TECTONICS`): depths in the corner-point grid are below
elevation 0, in the frame of the sea level. The result file itself writes
each surface without `TECTONICS`; when you plot a `SURFACE` from it, add
the `TECTONICS` of its step.

## 25. Synthetic seismic and wells

**Example 52_synthetic_seismic_margin** turns the final deposit into
seismic and well logs:

```toml
[synthetic]
matrix_velocity = [5500, 5500, 3500]  # m/s, per sediment
grain_density = [2650, 2650, 2700]
basement_velocity = 2400
basement_density = 2100
frequency = 250  # Hz, Ricker peak
sample_interval = 0.25  # ms
well_step = 0.1  # m

[[seismic]]  # dip line
file = "dip_line.sgy"
y = 5000
[[seismic]]  # strike line
file = "strike_line.sgy"
x = 11500

[[well]]
name = "W1_shelf"
x = 7000
y = 5000
```

How it is computed:
- Porosity comes from `[compaction]`, or from `porosity` and
  `decay_length` given here.
- Velocity follows the Raymer and Wood rock physics, and density
  follows from the porosity.
- Normal-incidence reflectivity is convolved with a Ricker wavelet.

What it writes:
- SEG-Y lines (one row or column; `[min, max]` for a strip; no `x` or
  `y` for a volume);
- LAS 2.0 logs with porosity, velocity, density, impedance, age,
  lithology and the synthetic trace;
- with `[[facies]]` or `[provenance]` in the run, also facies and source
  logs.

The frequency is high here because the example is only a few tens of
metres thick. Use 20–40 Hz to compare with field seismic.

## 26. Provenance, facies, budget and systems tracts

**Provenance. Example 53_rift_provenance_fans:**

```toml
[provenance]
basement = "bedrock"
channel = ["axial", "footwall", "footwall", "dipslope"]  # one per channel source
```

Each sediment is carried as one copy per source. Sources with the same
name are counted together. The result has:
- `PROV_<NAME>` maps (the part of each step's deposit from each source);
- the source volumes in the log;
- source curves in the wells;
- `sources` in `[[measure]]` tables.

Growth, pelagic rain and bedrock units can be named too (§4o).

**Facies. Example 54_shoreface_facies_cycles:** rules taken in order,
the first that holds wins.

```toml
[[facies]]
name = "fluvial_channel"
water_depth = [-1000, 0]  # above sea level
sediments = [1, 2]
fraction = [0.6, 1]
net = true
[[facies]]
name = "floodplain"
water_depth = [-1000, 0]
[[facies]]
name = "shoreface"
water_depth = [0, 10]
sediments = [1, 2]
fraction = [0.5, 1]
net = true
# ... offshore_transition, shelf_sand (thickness = [0.05, 1000]) ...
[[facies]]
name = "offshore_mud"  # everything else
```

The result has:
- `FACIES` for every step;
- after the run: `NET_TO_GROSS`, `NET_THICKNESS`, `NET_BODY` (the
  connected net bodies, ranked by volume) and `CONNECTED_FRACTION` (the
  part of the net in the largest body).

**Grain-class budget. Example 58_shelf_sediment_budget:**

```toml
[budget]
file = "examples/58_shelf_sediment_budget/output/budget.csv"
```

The file has one row per step and process, with the volume of each grain
class added to or taken from the deposit. The log ends with the totals,
which close on the change of the grid.

**Systems tracts. Example 60_shelf_systems_tracts:**

```toml
[sequence]
file = "examples/60_shelf_systems_tracts/output/sequence.csv"
```

Every step:
- the shoreline of the whole grid is measured: land area, length and
  mean move;
- the relative sea-level change at the shoreline is computed (sea level
  less uplift);
- the tract follows from both:
  - FSST: falling relative sea level;
  - TST: rising, with the shore moving landward;
  - LST: rising, with the shore moving basinward after a fall;
  - HST: rising, with the shore moving basinward after a transgression;
- the key surfaces BSFR, SB, MRS and MFS are placed where the tract
  changes.

The maps are `ACCOMMODATION`, `A_TO_S` and `SYSTEMS_TRACT`. The log ends
with a table of the tracts.

**Dip sections and points. Example 89_margin_trajectories_wheeler:**

```toml
[sequence]
sections = [[0, 7000, 300000, 7000]]  # m: land end first
points = [[180000, 7000], [200000, 7000], [220000, 7000]]
section_file = "examples/89_margin_trajectories_wheeler/output/sections.csv"
point_file = "examples/89_margin_trajectories_wheeler/output/points.csv"
wheeler_file = "examples/89_margin_trajectories_wheeler/output/wheeler.csv"
```

Every step, along each section (the measures of Ding et al. 2019):
- the shoreline and the shelf edge (where the slope steepens by more
  than `shelf_break_angle`, 0.025 degrees by default) and their
  trajectory classes (ARTC, DRTC, TTC, DTTC, STC for the shoreline;
  ascending, descending, transgressive, stationary for the shelf edge);
- dA and dS at the shoreline: the accommodation made and the net
  sediment; dA - dS is the change of water depth, and its sign and trend
  give the stacking class R, PA or APD;
- the area of deposit and of erosion along the section (the sediment
  flux per unit width).

At each point the same dA, dS and stacking, and the water depth. The
Wheeler file holds the water depth and the net sediment of every step
at every sample of the sections; `check_examples.py` draws the Wheeler
diagram from it (`wheeler.png`). The run itself does not change.

## 27. Changing values, ensembles and calibration

**`--set`** changes any value of the run file:
- the key is its path, with tables separated by `.` and array elements
  counted from 1;
- the value is written in TOML, and a string needs quotes inside the
  shell quotes.

```bash
python -m sedarch run.toml --set "dispersion[1].factor=0.05" \
  --set "time.sealevel_curve[2][2]=-20" --set "output='runs/b/result.gridb'"
```

**`--measures file.toml`** writes measures of the result to
`measures.csv`: thickness, volume, fraction, net-to-gross, elevation,
shoreline, or the misfit to an observed isopach or horizon map. Each can
be taken over a region, by sediment and by source (§7).

**Ensembles. Example 50_delta_supply_ensemble:**

```bash
python -m sedarch --ensemble examples/50_delta_supply_ensemble/ensemble.toml
```

```toml
run = "examples/50_delta_supply_ensemble/run.toml"
output = "examples/50_delta_supply_ensemble/output/ensemble"
method = "morris"
trajectories = 8  # 8 x (4 + 1) = 40 members
levels = 4
seed = 50
threads = 4

[[parameter]]
key = "channel[1].sources[1][5]"  # sand supply
min = 9.82331e-06
max = 4.91165e-05
# ... subsidence, sea level, dispersion (scale = "log")

[[measure]]
name = "shoreline_km"
kind = "shoreline"
# ... volume, sand fraction, net-to-gross in a well area, offshore mud
```

The members run `threads` at a time, each as its own
`python -m sedarch` process. `members.csv` gets the values and
measures of each member, and `sensitivity.csv` the Morris μ* and σ:
which value moves which measure most. Other methods are:
- `latin_hypercube`;
- `grid`;
- `list` (your own members).

**Calibration. Example 51_delta_calibration:** `method = "calibrate"`
with `[[target]]` tables:

```toml
method = "calibrate"  # Nelder-Mead simplex
max_runs = 120
tolerance = 0.02
initial_step = 0.25

[[target]]
measure = "sand_fraction"
value = 0.281419
sigma = 0.005
[[target]]
measure = "isopach_rms_m"  # thickness_misfit against an observed map
value = 0
sigma = 3
```

A simplex search finds the values that bring the measures nearest their
targets (each weighted by 1/σ), running its trial points together.
`best.csv` gets the best fit. The example is a twin experiment: its
observations come from a run with known values, which the calibration
recovers.

## 28. Long runs: checkpoints and stability

**Checkpoints. Example 55_gulf_rift_checkpoints:**

```toml
[checkpoint]
every = 15  # steps: after steps 15, 30, 45 and 60
keep = "all"  # "last" (default): only the newest
```

Each checkpoint (`result_<step>.ckpt`) holds the full state. If a run
stops:

```bash
python -m sedarch --restart examples/55_gulf_rift_checkpoints/output/result_30.ckpt \
  examples/55_gulf_rift_checkpoints/run.toml
```

This goes on from step 30, and the result is the same, byte for byte,
as a run without a stop. With a larger `step_count`, a finished run
runs on. A checkpoint refuses a run file whose inputs have changed. Checkpoints of
older versions are refused too; continue their results with
`continue_from`.

**Stability. Example 56_ria_stability_control:** every run ends with a
table of each explicit scheme. For each it gives:
- the increments it needed and used;
- the largest diffusion number it reached against its limit;
- the calls that a cap cut short.

A warning names the scheme and what to change.

```toml
[stability]
diffusion_number = 0.2  # at most per increment
cap_factor = 15  # on every cap of increments and passes
on_limit = "warn"  # "stop": stop the run when a cap is reached
```

`diffusion_number` sets the sub-steps of slope dispersion (default 1; any
value above 0 is stable, a smaller one is more accurate) and, up to 0.25,
adds increments to hillslope diffusion. `cap_factor` raises the caps that
keep runaway cases short.

**How large is the error of the step?**

```bash
python -m sedarch --check-step examples/12_pinnacle_field/run.toml
```

runs the file three times: as given, with twice the sub-steps, and as
given from a starting surface shaken by up to 5 cm (`--check-shake 0.1`
for 10 cm; the 5 cm is ASSUMED). It reports, for the second and the third
against the first, the mean, the 99th percentile and the largest
difference of the surface at the end, the change in land area and in the
volume of each sediment. When the difference of the step is not larger
than that of the shaken start, more sub-steps cannot be shown to help,
and it says so. It is an estimate, not a bound, and it compares the
model with itself, not with nature. It takes about four times as long as
the run. The results of the second and third runs are written beside the
result, as `result.check2.gridb` and `result.check3.gridb`.

Runs with rivers, stream power or platforms that can drown can differ by
tens of metres at single points between two good runs: judge them by
several starts, not by one map.

## 29. Troubleshooting

| Symptom | What to check |
|---|---|
| The run stops at once with `file:line` | a misspelled key, a wrong type, a map of the wrong size, a missing `factor`, a step count that is not a whole number, missing `diameters` or `base_fractions`; the message says which |
| The run stops with "the balance does not close" | a process changed the volume of sediment by more than it took in and gave out, or raised the rock; the message names the process, the time and the amount. Please report it with the run file |
| Checkerboard or spiky surfaces | the stability table at the end of the log: set `[stability] diffusion_number = 0.2`, or reduce the `step_duration` |
| A warning that a cap was reached | raise `[stability] cap_factor`, or reduce the process strength; `on_limit = "stop"` makes it an error |
| Nothing is deposited | the sources are on the grid (x, y in m from node (0, 0)); the sediment supply has one number per sediment type; `factor` is not 0; the curves are not 0 over the elevations of interest |
| A channel stops in a hollow | it fills closed hollows first; more water or a smaller hollow, or dispersion to smooth the start surface |
| Waves do nothing | `sed_factor` above 0 so that they move sediment; the azimuth is where the waves come *from* (90 = east) |
| A fault moves the wrong side | `hw_side` is relative to the trace direction (chapter 15) |
| Lateral fault motion does nothing | motion under half a cell over the run moves no columns; use a higher rate or smaller cells |
| Different results after a code change | run the examples again into a copy of `examples/` (`run_examples.py`) and compare each result with the stored one (`cmp`): every example must stay byte-identical unless the change is meant to alter results |
| Slow runs | install numba (README), which compiles dispersion and the channel profiles; the channel and dispersion schemes dominate, and with `[wave_fronts]` `transport = "shoreface"` the sediment moved by waves, and with `"average"` waves over mud in shallow water, which need many sub-steps (chapter 6); fewer sediment types, larger cells or longer steps help; an ensemble runs members in parallel (`threads`) |

Two runs of the same input give the same bytes. Any difference
therefore comes from a change in the input or the code.

## 30. Index of examples by topic

| Topic | Examples |
|---|---|
| Dispersion, channels | 01 scree apron, 02 braided gravel sheet, 04 bird's-foot lobes |
| Rivers with bends, belts and flood mud | 03 sinuous floodbelt (the Mississippi near Ferriday at real size) |
| Turbidity currents | 13 basin-floor lobes, 14 gullied slope (gullies buried by mud) |
| Waves, longshore currents | 05 cuspate wavefront, 07 strandplain drift, 22 longshore spit (longshore currents) |
| Sheet flow | 23 sheetflood fan delta, 40 fan-delta collapse |
| Tides | 06 tidal funnel (the Fly River delta at real size), 21 incised valley fill (the Gironde at real size), 42 macrotidal estuary, 56 ria stability control |
| Carbonate growth | 08 ooid ramp, 09 windward rim, 10 lagoon ring, 11 reef versus river, 12 pinnacle field, 24 reef gap fans, 48 carbonate factory ramp, 78 producer community ramp, 79 river-fed carbonate bay |
| Karst, cementation | 41 karst cycle platform, 49 cemented platform top |
| Light factories, automaton | 92 light factory mosaic |
| Dormant factories, eustasy | 93 exposed factory cycles |
| Carbonate transport (active layer) | 94 active layer ramp |
| Carbonate platform under wave drift (own set-up) | 95 trade-wind atoll |
| Carbonate facies statistics | 96 keep-up factory statistics |
| Carbonate platform validation | 97 Central Luconia platform |
| Onshore carbonate transport, islands | 98 onshore island progradation |
| Carbonate platform to seismic | 99 Luconia platform to seismic |
| Carbonate downslope transport | 100 Carried facies down the steepest slope |
| Pelagic rain, organic matter | 14 gullied slope, 43 pelagic drape and CCD, 44 silled-basin source rock |
| Eroding land | 34 thrust range and foreland, 36 orographic range rain, 47 cuesta scarp retreat, 61 upland river margin (landform dynamics), 67 orographic rain shadow (landform dynamics), 68-74 one uplifting block under each erosion law, 75 rock units under an uplifting block (landform dynamics) |
| Wind-blown sediment | 80 deflation plain and lake, 84 beach-fed dune field, 85 sand sea and damp sand sheets, 86 outwash loess blanket |
| Environment classes | 81 half-graben fan deltas and reefs, 82 its twin without clastics, 83 classed community ramp, 84-86 |
| Slope failure | 40 fan-delta collapse |
| Compaction, backstripping | 25 compacting mud delta, 46 backstripped shelf margin |
| Sea level | 18 falling-stage wedge, 19 drowning shoreline, 20 cyclothem stack, 21 incised valley fill, 60 shelf systems tracts, 89 margin trajectories and Wheeler diagram |
| Extension | 15 half-graben lake, 26 relay ramp rift, 29 listric rollover delta, 31 footwall uplift gulf, 53 rift provenance fans, 55 gulf rift checkpoints, 59 imported fault interpretation |
| Strike-slip | 17 releasing bend trough, 28 offset fan belt, 87 strike-slip offset drainage (horizontal motion) |
| Compression | 16 thrust-front wedge, 30 blind thrust fold, 32 fault-bend piggy-back, 33 detachment fold growth, 34 thrust range and foreland, 35 thrust-load foredeep, 37 critical-taper wedge, 38 trishear folded layers, 39 thrust stack repeat |
| Flexure, thermal subsidence | 27 flexural sag delta, 35 thrust-load foredeep, 46 backstripped shelf margin, 88 migrating flexural foredeep (general plate) |
| Salt | 45 salt withdrawal minibasins |
| Ensembles, calibration | 50 delta supply ensemble, 51 delta calibration |
| Synthetic seismic and wells | 52 synthetic seismic margin (wells also in 53, 54, 55) |
| Provenance, facies | 53 rift provenance fans, 54 shoreface facies cycles, 57 deltaic reservoir export |
| Export, budget, import | 57 deltaic reservoir export, 58 shelf sediment budget, 59 imported fault interpretation |
| Checkpoints, stability | 55 gulf rift checkpoints, 56 ria stability control |
| High-energy events | 62 tsunami sand sheet, 63 outburst flood fan, 64 storm washover reworking, 65 tsunami sensitivity ensemble |

Each example folder has a `NOTE.md` with its analog, what to look for
and the measured values. [examples/README.md](../examples/README.md)
lists them all.
