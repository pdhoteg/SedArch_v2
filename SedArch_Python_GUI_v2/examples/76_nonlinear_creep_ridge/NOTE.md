# Non-linear creep on a ridge

**Setting.** A ridge 1 km x 600 m (10 m cells), nearly flat at first, rises at 0.15 m/ka for 3 Ma between channels that hold its rim at base level and take the ground away; the rivers are off, and the ground creeps down the hillslopes with the non-linear law of Roering et al. (1999), q = K S / (1 - (S/Sc)^2), K 3.2 m2/ka and Sc 1.25 (their calibration for the Oregon Coast Range): the flux grows without bound as the slope nears Sc, so hillslopes are convex near the divides and planar below, never steeper than Sc.

**Nearest analog.** soil-mantled hillslopes of the Oregon Coast Range, convex at the divides and planar below (Roering et al. 1999).

**What to check.** The log ends with the landform-dynamics totals: creep moves 1.615 km3 and 0.178 km3 leaves over the rim. check_examples.py prints the crest of the middle profile, the hillslope gradients against the steady state of eq. 8 of Roering et al. (1999) with the soil flux U x from the divide (S = Sc^2 (sqrt(K^2 + (2 U x/Sc)^2) - K)/(2 U x)), the steepest gradient against the limit slope and the lowering against the uplift over the last 10 steps, and draws slope.png (the profile and the gradients against the two steady states). The ridge is in a steady state (lowering/uplift 0.999) and has the shape of the law: convex at the divide and nearly planar below, the gradient rising from 0.42 to 1.18, within 1.0 % of eq. 8 at every link but the one into the rim. The crest stands 311.8 m high against 311.2 m for eq. 8; with linear creep (the same K) the gradient would grow without bound and the crest would need 2039 m. The steepest gradient stays below the limit slope (1.18 against 1.25); only the link into the rim, held at base level, is steeper (1.33), where the law is capped at 0.95 of the limit (r^2).

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/76_nonlinear_creep_ridge/run.toml
```

The result is written to `examples/76_nonlinear_creep_ridge/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 76_nonlinear_creep_ridge` prints the measures to compare with the analog.
