# Backstepping isolated platform

**Setting.** A round isolated platform (15 m deep at the centre to 100 m at the edge; 100 x 100 cells of 100 m) under a eustatic rise of 300 m and 40 m/My of subsidence in 3000 ka (140 m/My relative), in steps of 10 ka; three light factories (0.70, 0.45 and 0.25 m/ka, the light curves of Wang, Burgess and Rankey 2026, Table 1) whose production scales with their like neighbours (4 to 10, best at 7); half of what each makes is carried by a current to the north (spread 22.5 degrees, none deeper than 10 m; cross_platform_transport = true) and what it carries is laid on the slope, none deleted; open floor goes to the factory that makes most at its depth, a producer buried by carried sediment must meet the colonise rule again, exposure empties a node; the platform top (water under 70 m, where the third factory makes 0.1 m/ka) and its backstep are tracked each step (platform_trajectory = true, our backstepping distance: the net move of the top when it moves in one direction). Our choices: the quartic bell of the initial floor, the third factory's light as an equal saturation under the one insolation, repose angles of 20, 20 and 5 degrees.

**Nearest analog.** drowning of isolated carbonate platforms by backstepping under a fast relative rise with sediment exported from the platform top (Wang, Burgess and Rankey 2026, Communications Earth & Environment 7, 516; their forcing and factories, our physics and our backstepping metric).

**What to check.** one platform top of 35.8 km2 at 10 ka shrinks to 18.7 km2 at 500 ka, 13.8 at 1000 ka and 4.5 km2 at 3000 ka, its loss fastest at 1240 ka (BsT 45 km2/My); the upcurrent (south) margin breaks into pinnacles (most areas 27 at 1450 ka, 12 at the end) while the top moves 1.91 km north, downcurrent (BsD 19.1 cells, BsM 0.086); 1.64 km3 is entrained, 0.24 km3 laid by gravity flows and none carried off the grid; the north flank is an apron of carried sediment of the first factory; a top survives at 3000 ka: the platform backsteps but does not drown in 3 My

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/102_backstepping_isolated_platform/run.toml
```

The result is written to `examples/102_backstepping_isolated_platform/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 102_backstepping_isolated_platform` prints the measures to compare with the analog.
