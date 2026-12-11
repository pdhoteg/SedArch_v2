# Half-graben without clastic input: twin of the fan-delta run

**Setting.** The river-fed bay of the Langhian Valles-Penedes half-graben (Gratacos et al. 2009, Table 1; example 79) with each step classed by its environment ([paleoEnvironment.classes]): the reef community builds reefs, the water joined to the open south-west is shoreface, inner, mid and outer ramp by the effective fair-weather and storm wave bases of an epeiric-neritic basin (8 and 30 m, Immenhauser 2009, Table 1; Burchette and Wright 1992), slope where the sea floor is steeper than 1 degree; the six rivers bring the same fresh water but no sediment, the twin of the previous example.

**Nearest analog.** Early Langhian (middle Miocene) Valles-Penedes Basin, Catalan Coastal Ranges (Gratacos et al. 2009; Permanyer 1990): fan deltas prograding from the faulted margin into a bay whose carbonate ramp and reefs grow on the Garraf horst, away from the clastic input.

**What to check.** The twin of 81: with no clastic input the deposit is all carbonate up to the mouths and the reef takes 0.93 of the node-steps within 5 km of them (81: 0.24), 0.56 over the bay (81: 0.24); the deposit is 26.0 km3 (81: 20.0); shoreface only where nothing is laid. The ramp zones keep their depths: inner ramp 0-7 m, mid ramp 10-29 m, outer ramp 32-56 m.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/82_half_graben_no_clastics/run.toml
```

The result is written to `examples/82_half_graben_no_clastics/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 82_half_graben_no_clastics` prints the measures to compare with the analog.
