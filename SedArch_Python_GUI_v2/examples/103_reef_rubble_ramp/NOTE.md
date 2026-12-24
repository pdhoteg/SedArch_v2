# Reef and rubble ramp

**Setting.** The ramp, sea level and factories of example 94 (0.5, 0.4 and 0.1 m/ka, k 0.8, 0.1 and 0.005 1/m; 0.05 m/ka of the deposit broken down, half-life 0.1 ka) with three changes: what breaks down from the reef (euphotic) deposit joins a fourth factory, rubble, that makes nothing and moves at 5 m/yr per unit slope (breaks_down_to); breakdown and the active layer reach 1 m above sea level, the high-water line of a 2 m tidal range (reworked_above_sea); a reef node that makes less than 0.05 m/ka in a step is abandoned (abandon_below). Our choices: the tidal range, the rubble speed (a tenth of the reef sand), the abandonment rate (a tenth of the reef's peak rate).

**Nearest analog.** reef-derived rubble and sand aprons on the leeward side of reefs and in their back-reef (CarboKitten, Hidding et al. 2026: intertidal zone, disintegration transfer and automaton feedback; our own forms).

**What to check.** The log lists the four factories (the reef with 'a wet node whose community would make under 0.05 m/ka empties' and 'breaks down to rubble', the rubble not cellular), the active layer reaching 1 m above sea level, and ends with what each made (reef 1.090, oligophotic 3.299, aphotic 1.493, rubble 0 km3), the active-layer totals (4.537 km3 taken back, 10.417 settled, 0.003 loose at the end), the settled volume of each factory (reef 1.089, oligophotic 5.520, aphotic 3.277, rubble 0.531 km3) and 2839 held nodes emptied. check_examples.py closes the mass of the active layer (made 5.883 + taken back 4.537 = 10.420 km3 = settled 10.417 + loose 0.003, difference 4e-5), compares the loose layer with (r + P) t / ln 2 (both 16.9 mm on the wet nodes in the second half) and draws ramp.png. What the reef breaks down becomes rubble: 0.531 km3 settles as rubble, 0.211 km3 of it is left in the deposit (the rest breaks down again), and the reef keeps 0.877 km3 of the 1.090 it made. Abandonment empties reef nodes deeper than about 5 m, where the reef's rate falls below a tenth of its peak; the oligophotic factory takes them (3.299 km3 against 2.453 without abandonment, same run with abandon_below = 0), the reef itself makes slightly more (1.090 against 1.026). With CarboKitten's rule (judging what was laid, capped by the room to grow) the same run left the reef 0.05 km3 at any threshold from 0.01 to 0.05 m/ka. The platform builds a flank dipping 3.1 degrees at x = 9.9 km with 0.9 m of water on its top at the end. No number was tuned; the tidal range, the rubble speed and the abandonment rate are our choices.

Run (from `SedArch_Python_GUI_v2`):

```bash
python -m sedarch examples/103_reef_rubble_ramp/run.toml
```

The result is written to `examples/103_reef_rubble_ramp/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 103_reef_rubble_ramp` prints the measures to compare with the analog.
