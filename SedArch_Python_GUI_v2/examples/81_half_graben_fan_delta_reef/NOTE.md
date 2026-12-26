# Half-graben fan deltas and reefs: environment classes

**Setting.** The river-fed bay of the Langhian Valles-Penedes half-graben (Gratacos et al. 2009, Table 1; example 79) with each step classed by its environment ([paleoEnvironment.classes]): the reef community builds reefs, the water joined to the open south-west is shoreface, inner, mid and outer ramp by the effective fair-weather and storm wave bases of an epeiric-neritic basin (8 and 30 m, Immenhauser 2009, Table 1; Burchette and Wright 1992), slope where the sea floor is steeper than 1 degree; the six rivers bring their clay and sand as in example 79, and a twin run (next example) has the same rivers without sediment.

**Nearest analog.** Early Langhian (middle Miocene) Valles-Penedes Basin, Catalan Coastal Ranges (Gratacos et al. 2009; Permanyer 1990): fan deltas prograding from the faulted margin into a bay whose carbonate ramp and reefs grow on the Garraf horst, away from the clastic input.

**What to check.** The clastic shutdown against the twin run (82): within 5 km of a river mouth the deposit is 31 % carbonate (82: 100 %), reef in 0.24 of the node-steps (82: 0.93) and shoreface in 0.34 (82: none); 5-10 km out 59 % carbonate and reef 0.22 (82: 0.78); beyond 10 km 84 % carbonate. Over the run shoreface takes 10 % of the node-steps; the ramp zones sit at their wave bases: inner ramp 0-6 m, shoreface 0-7.3 m, mid ramp 9-29 m, outer ramp 31-56 m deep (5th-95th percentiles), as the fan deltas of the Valles-Penedes margin end the reef and ramp next to them while the horst far from the rivers keeps its reefs (Gratacos et al. 2009). `check_examples.py` prints both runs by distance from the mouths and writes classes.png.

Run (from `SedArch_Python_GUI_v2`):

```bash
python -m sedarch examples/81_half_graben_fan_delta_reef/run.toml
```

The result is written to `examples/81_half_graben_fan_delta_reef/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 81_half_graben_fan_delta_reef` prints the measures to compare with the analog.
