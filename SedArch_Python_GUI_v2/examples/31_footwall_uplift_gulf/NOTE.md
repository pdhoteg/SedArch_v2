# Footwall uplift gulf: elastic dislocation on a rift margin

**Setting.** A normal fault (dip 50, from the surface to 10 km depth) moves an elastic crust: the hanging wall subsides and the footwall rises, both fading over several km (Okada solution, slip tapered toward the fault tips); rivers cross the rising footwall into the deepening gulf.

**Nearest analog.** southern margin of the Gulf of Corinth (Greece): uplifted footwall terraces and Gilbert-type fan deltas.

**What to check.** The log gives the response: at most 0.65 m of hanging-wall subsidence and 0.14 m of footwall uplift per m of slip, at the fault centre (step about sin(50) = 0.77 of the slip), less toward the tips. After 150 m of slip the footwall next to the fault has risen about 17 m, still about 9 m 2.5 km away, and the hanging wall has sunk about 85 m, still 20 m 8 km away: broad, smooth flanks, unlike the decay profile. The rivers cut into the rising upland; the coast stays at the fault scarp, worn back about 0.8 km; the eroded sediment builds a coarse wedge up to about 75 m thick against the fault and fan deltas spreading into the gulf, mud farther out (west-east section at y = 5 km).

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/31_footwall_uplift_gulf/run.toml
```

The result is written to `examples/31_footwall_uplift_gulf/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 31_footwall_uplift_gulf` prints the measures to compare with the analog.
