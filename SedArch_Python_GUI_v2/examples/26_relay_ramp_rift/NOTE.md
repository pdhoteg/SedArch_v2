# Relay ramp rift: two overlapping normal faults that link

**Setting.** Two en-echelon normal faults overlapping across a relay ramp; a river enters the rift through the ramp; the faults hard-link through the ramp half way through the run; the faults move at the start of each step, in two sub-steps.

**Nearest analog.** relay ramps of the Gulf of Suez rift, Egypt, and of the Gulf of Corinth rift, Greece.

**What to check.** Before linkage (40 ka) two hanging-wall depocentres, about 28 m of subsidence each, are separated by the relay ramp (about 13 m at x = 6.2, y = 5.2 km), which carries the river into the rift; the log reports the link. After it a diagonal breaching fault cuts the ramp and the joined fault subsides along its whole length: at the ramp from 0.33 to about 0.97 m/ka, and its fill thickens from about 7 m before the link to about 42 m after it. The summary shows the faulted area growing (fault subsidence first step: max 0.89 m/ka over 53 km2; last step: max 1.05 m/ka over 60 km2), wedges thickening into the faults (max about 71 m), footwalls eroded (about 0.4 km3) and the shoreline about 1.3 km farther west. Changing order to "end" or substeps changes the fill a little (0.84 to 0.95 km3 for end/1 to start/4), never the fault motion.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/26_relay_ramp_rift/run.toml
```

The result is written to `examples/26_relay_ramp_rift/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 26_relay_ramp_rift` prints the measures to compare with the analog.
