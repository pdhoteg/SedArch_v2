# Listric rollover delta: growth fault with inclined shear

**Setting.** A listric normal fault (dip 60 at the surface, flattening into a detachment at 3 km) cuts a delta shelf; the hanging wall collapses by antithetic inclined shear (60 degrees), so it subsides most at the fault and rolls over toward it; two rivers feed the delta across the fault.

**Nearest analog.** syn-depositional growth faults of the Niger Delta and the Texas Gulf Coast (Frio Formation).

**What to check.** Fault subsidence per step is the same at the start and the end (constant slip, about 1.15 m/ka at the fault). After 150 m of slip the hanging wall has sunk about 100 m next to the fault, half of that 2 km away and a tenth 6 km away (detachment depth / tan(dip), widened by the shear angle): a rollover basin dipping back toward the fault. It fills with a growth wedge up to about 80 m thick against the fault (west-east section at y = 5 km), sand and gravel at its foot, thinning basinward; the rivers cannot keep up, so the shoreline steps back about 2 km and the footwall coastal plain keeps only channel belts.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/29_listric_rollover_delta/run.toml
```

The result is written to `examples/29_listric_rollover_delta/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 29_listric_rollover_delta` prints the measures to compare with the analog.
