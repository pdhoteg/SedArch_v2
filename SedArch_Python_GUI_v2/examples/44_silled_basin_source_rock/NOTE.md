# Silled basin source rock: organic-rich mud under stagnant water

**Setting.** Hemipelagic clay and pelagic ooze rain on a shelf and into an enclosed basin; the water below its sills is stagnant and anoxic, so more of the organic carbon of the surface production (250 gC/m2/a) is buried there than on the oxic shelf.

**Nearest analog.** Cariaco Basin (Venezuela) and the Black Sea (laminated organic-rich muds); Kimmeridge Clay of the North Sea.

**What to check.** The water below the sills (more than 100 m of it in the basin) holds no oxygen (OXYGEN_MAP 0 from x = 5 to 12 km) all through the run, while the shelf and the open water beyond the eastern sill stay oxic (1). The basin floor aggrades 18-25 m of clay and ooze in 500 ka (4-5 cm/ka) and its TOC (TOC_MAP) is 7-9 %, rising to 12-13 % on its flanks, where less mud dilutes the carbon; the oxic shelf has 1-2 % and the water outside the sill 0.6 %. The run buries 159 Mt of organic carbon; with stagnant_depth = 0 (no stagnation) the same basin gets 0.3-0.6 % TOC and the run buries 35 Mt. A few nodes on starved sills reach 20-35 % (0.5 % of the deposits).

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/44_silled_basin_source_rock/run.toml
```

The result is written to `examples/44_silled_basin_source_rock/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 44_silled_basin_source_rock` prints the measures to compare with the analog.
