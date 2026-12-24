# Runge-Kutta ramp with two wave fields

**Setting.** The ramp, sea level and three factories of example 94 (0.5, 0.4 and 0.1 m/ka; breakdown 0.05 m/ka, half-life 0.1 ka) with five options: the active layer stepped by fourth-order Runge-Kutta (transport_solver = "rk4"); the factories see the water above the loose layer (loose_in_depth); the euphotic factory reads its depth profile from a table of 9 depths (its light curve sampled at 0, 1, 2, 3, 4, 6, 8, 10 and 15 m); the oligophotic factory makes half as much from 400 to 500 ka (its own production_curve); and the euphotic and oligophotic sediment drift with two wave fields, a swell onshore (to 270 deg, at most 2 and 1 m/yr) and a longshore field (to 0 deg, at most 1 and 0.5 m/yr), fastest at 20 m of water. Our choices: the table depths, the window and the wave speeds.

**Nearest analog.** our own set-up, not a published run; the options follow CarboKitten v0.7-0.8 (Hidding et al. 2026; its Runge-Kutta transport, interpolated production, production windows, several wave fields and the active layer counted in the water depth); wave speeds of the size of its Table 4.

**What to check.** The log names the solver (fourth-order Runge-Kutta), says the factories see the water above the loose layer, lists the euphotic depth table, the oligophotic production curve and the two wave fields of each, and ends with what each factory made (euphotic 1.030, oligophotic 2.286, aphotic 1.522 km3), the active-layer totals (4.445 km3 taken back, 9.280 settled, 0.002 loose at the end, at most 67 transport sub-steps in a step) and the least loose value, 0 m: with the sub-steps the Courant limit asks, Runge-Kutta never drove the layer negative. check_examples.py closes the mass of the active layer (made 4.838 + taken back 4.445 = 9.283 km3 = settled 9.281 + loose 0.002, difference 4e-6), compares the loose layer with (r + P) t / ln 2 (both 14.4 mm on the wet nodes in the second half) and draws ramp.png. Against example 94 (same ramp, exact solver, light curve, no window, no waves): the table of 9 depths makes the euphotic volume almost the same (1.030 against 1.034 km3), the window takes 0.172 km3 off the oligophotic factory (2.286 against 2.458), and the onshore swell holds sediment on the platform: the margin stands at x = 7.7 km instead of 8.0 with a flank of 3.3 degrees instead of 2.5, and 1.2 m of water on the top at the end (1.4 in 94). No number was tuned; the table depths, the window and the wave speeds are our choices.

Run (from `SedArch_Python_GUI_v2`):

```bash
python -m sedarch examples/105_solver_wave_ramp/run.toml
```

The result is written to `examples/105_solver_wave_ramp/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 105_solver_wave_ramp` prints the measures to compare with the analog.
