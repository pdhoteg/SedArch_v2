# Rift provenance fans: footwall, axial and dip-slope supply

**Setting.** A marine half-graben on a normal border fault fed from three sides: gravelly fans off the footwall, an axial river from the north and a small stream down the hanging-wall dip slope; the eroded footwall bedrock is a fourth source. [provenance] names the sources and the result maps the part of the deposit from each; two synthetic wells log the sources with depth.

**Nearest analog.** footwall fan deltas and axial deltas of the Gulf of Corinth rift (Greece) and the Gulf of Suez rift (Egypt), where clast and heavy-mineral provenance separates footwall from axial supply.

**What to check.** The border fault drops the hanging wall by up to 72 m and the trough fills with a wedge of up to 64 m (0.82 km3 of deposit, 32 % gravel). The log gives the source of the deposit: bedrock 0.442 km3 (54 %: the footwall scarp and the dip slope eroded and reworked), footwall fans 0.225 km3 (28 %), axial river 0.099 km3 (12 %), dip-slope stream 0.045 km3 (6 %); check_examples.py finds the same parts from the PROV_ maps of each step (within 1 %) and that they sum to 1 (within 3e-7). In provenance.png the sections show the fill starting with reworked bedrock and dip-slope sand, then footwall gravel along the fault interfingering with axial sand that spreads south from the north end of the trough. The wells log the sources with depth (PROV_ curves): W1_fault, 48.5 m, mostly footwall (54 %) with axial (17 %), bedrock (17 %) and dip-slope (12 %) beds; W2_axial, 18.0 m, axial 35 %, footwall 47 %. Run without [provenance] the model is the same to roundoff (channel paths, sensitive to roundoff, move a little); a [[measure]] with sources = "axial" gives 0.0994 km3, as the log.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/53_rift_provenance_fans/run.toml
```

The result is written to `examples/53_rift_provenance_fans/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 53_rift_provenance_fans` prints the measures to compare with the analog.
