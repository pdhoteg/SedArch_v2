# Erosion law: rock units under an uplifting block

**Setting.** The block of example 68 (detachment-limited rivers) rises at 1 m/ka for 5 Ma through flat-lying rock: 1000 m of weak mudstone (3 x the erodibility, shedding mud) over 1500 m of hard sandstone (0.25 x, shedding sand) over the basement (1 x), set by [[bedrock_unit]]; the rivers cut each unit in turn as the rock rises through the surface; creep spreads a thin veneer of debris, through which the rock shows over an active layer of 2 m.

**Nearest analog.** uplifting ranges whose relief follows the rock type, hard units standing higher (Hack 1957; Duvall et al. 2004 for the steepness of channels on hard and weak rock).

**What to check.** The log lists the two units and the active layer and ends with the landform-dynamics totals: the rivers erode 5280 km3, creep moves 94 km3 and 5288 km3 leaves over the rim. BEDROCK_UNIT_MAP shows the rock at the surface: the mudstone until 1.02 Ma, the sandstone from 1.03 Ma (all of the block from 1.05 Ma) to 2.52 Ma, then the basement (all of it from 2.67 Ma); the flat units come out over the whole block within some 30-140 ka, as the relief is small against their thickness. The relief follows the rock: a mean of 17 m (at most 27 m) on the weak mudstone, 92 m (202 m) on the hard sandstone and 31 m (59 m) on the basement, each within 5 % of its last value less than 0.2 Ma after the rock comes out. check_examples.py prints, for the last step of each unit, the channel slope against the steady slope U/(f K) (P A)^-1/2 of its factor f: 1.01 on the mudstone, 1.03 on the sandstone and 1.03 on the basement, so at the same drainage area the channels are four times as steep on the sandstone as on the basement, as the law asks; without creep the slope is the steady one to 0.1 % on all three. Creep keeps a thin veneer of debris on the bed; a step cuts it first and then the rock with its own factor for the time left, so the hard rock is not hidden by its debris: active layers of 0, 0.5, 2 and 10 m give 1.02 to 1.04 on the sandstone. The rest of the report is as in examples 68-74, for the end (basement).

Run (from `SedArch_Python_GUI_v2`):

```bash
python -m sedarch examples/75_law_rock_units_block/run.toml
```

The result is written to `examples/75_law_rock_units_block/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 75_law_rock_units_block` prints the measures to compare with the analog.
