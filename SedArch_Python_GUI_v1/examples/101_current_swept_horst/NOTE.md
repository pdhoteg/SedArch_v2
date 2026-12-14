# Current-swept platform on a horst

**Setting.** An isolated platform on a horst (crest 25 m deep, 6 km wide, basins 70 m deep; 80 x 81 cells of 200 m) under regional subsidence of 180 m/My and a 120 m sawtooth eustasy of period 250 ka, 1000 ka in steps of 2 ka, with the three factories of Masiero et al. (2020): reef, interior 1 and interior 2 (4.5, 2.5 and 2.5 m/ka, grains 0.5, 0.1 and 0.05 mm, 0.4, 0.85 and 0.85 of what they make free to move) on the light curves of the 2025 CarboCAT; a current of 15 Pa (20 tanh(1)) sweeps east (spread 22.5 degrees), none deeper than 10 m (2025 CarboCAT); the 0.05 mm grains go in suspension, the others as bedload, and become gravity flows where the slope stress beats the current (cross_platform_transport = true); the hanging walls sink 0.333 m/ka and the footwall rises 0.033 m/ka (1 and 0.1 km in their 3 My). Our choices: the fault motion as a rate map (no fault slip), no wave energy limits and no pelagic factory, only the first 1000 of their 3000 ka, in steps of 2 ka (theirs 1 ka).

**Nearest analog.** Model run 1 of the enhanced CarboCAT (Masiero et al. 2020, Computers & Geosciences 138, 104453, Sect. 2.2, Fig. 8, Tables 1-3): an isolated horst platform with high-stand shedding of fine-grained sediment into the leeward basin; with more sediment free to move (run 1b) the platform accumulates less and the basins receive more.

**What to check.** The current and the gravity flows entrain 17.7 km3 of the 52.4 km3 made (reef 2.1, interior 1 5.1, interior 2 10.5); gravity flows lay 10.1 km3, 2.3 km3 leaves the grid. The horst stays an isolated platform, its top 150 to 180 m above the start level, the windward basin floor 300 to 330 m below and the leeward one 65 to 170 m below, and it sheds to the leeward side: the leeward basin (x > 3 km) holds 8.3 km3 of carried sediment, the windward one 3.8 km3, and of the fine interior 2 grains (0.05 mm, in suspension) 5.8 against 2.7 km3 (Masiero et al.: high-stand shedding of fine-grained sediment into the leeward basin). Isolated build-ups rise from the leeward hanging-wall basin (their Fig. 8 caption: isolated pinnacle reefs on the hanging-wall basin). Not reproduced: the preferential reef growth on the windward crest (reef share 0.30 windward, 0.27 leeward), which their wave-energy limits make and this run leaves out. check_examples.py prints the volumes by zone and draws horst.png. No number is tuned: rates, grains and shares are theirs (Tables 1-3), light curves and current those of the 2025 CarboCAT

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/101_current_swept_horst/run.toml
```

The result is written to `examples/101_current_swept_horst/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 101_current_swept_horst` prints the measures to compare with the analog.
