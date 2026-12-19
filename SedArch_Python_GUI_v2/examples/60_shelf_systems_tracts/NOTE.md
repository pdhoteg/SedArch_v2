# Shelf systems tracts: shoreline trajectory through a sea-level cycle

**Setting.** A mud-rich river builds a delta into a shallow bay through a stillstand, a 2 m fall, a lowstand, a rise and a second stillstand, on a slowly basinward-subsiding margin; [sequence] measures the shoreline of the whole grid in every step, names the systems tract of the step from the relative sea-level change at the shoreline and the move of the shoreline, and maps the accommodation, A/S and the tract of each layer.

**Nearest analog.** the shoreline-trajectory classes (Helland-Hansen and Martinsen 1996) and systems tracts (Catuneanu 2006) of late Quaternary shelf deltas built through a sea-level cycle, such as the forced-regressive wedges and lowstand deltas of the Rhone and Po shelves.

**What to check.** The log ends with the tracts: HST 35 steps (0.142 km3 deposited), FSST 16 (0.041), TST 4 (0.010) and no LST, and the key surfaces in the order of the cycle: BSFR at 24 ka (sea level starts to fall), SB and MRS together at 56 ka (the rise starts while the lowstand shoreline is still, so there is no lowstand tract) and MFS at 64 ka (after the flooding the shoreline first moves 71 m basinward). The shoreline advances 0.85 km in the first highstand and 2.1 km in the fall (190-320 m a step), is still during the lowstand (20-30 m landward a step, under still_move, so the FSST goes on), goes back 1.8 km in the 8 ka rise and barely moves in the last 46 ka (under 0.1 km: the delta fills the flooded bay; a still shoreline keeps the tract). sequence.csv has a row a step; check_examples.py checks that every tract follows the rules from its relative sea-level change and shoreline move (55 of 55), works out the land area of every step again from the result (the same within 0.0001 km2) and checks the SYSTEMS_TRACT maps (55 of 55); strat_analysis.py (SedArchPostPro), from the shoreline along the dip section through the river only, picks the same tract in 49 of 55 steps. Of the deposit left at the end 0.102 km3 is HST, 0.025 FSST and 0.005 TST. sequence.png shows sea level, the shoreline and its move in each step coloured by tract, and the dip section with the layers by tract. The numbers are those of double precision; with SEDARCH_PRECISION=32 the lowstand shoreline moves basinward again (an LST of 4 steps, SB at 48 ka, MRS at 56 ka, MFS at 72 ka).

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/60_shelf_systems_tracts/run.toml
```

The result is written to `examples/60_shelf_systems_tracts/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 60_shelf_systems_tracts` prints the measures to compare with the analog.
