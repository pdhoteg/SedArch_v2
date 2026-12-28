# Silled basin source rock: organic-rich mud under stagnant water

**Setting.** Hemipelagic clay and pelagic ooze rain on a shelf and into an enclosed basin; the water below its sills is stagnant and anoxic, so more of the organic carbon of the surface production (250 gC/m2/a) is buried there than on the oxic shelf.

**Nearest analog.** Cariaco Basin (Venezuela) and the Black Sea (laminated organic-rich muds); Kimmeridge Clay of the North Sea.

**What to check.** The water below the sills (more than 100 m of it in the basin) holds no oxygen (OXYGEN_MAP 0 from x = 5.3 to 13 km) all through the run, while the shelf and the open water beyond the eastern sill stay oxic (close to 1). The basin floor aggrades 16-26 m of clay and ooze in 500 ka (3-5 cm/ka) and its TOC (TOC_MAP) is 7-9 %, rising to 10-17 % at the foot of the steep wall, where less mud dilutes the carbon; the wall itself stays bare rock. The oxic shelf has 1-2 % and the water outside the sill 0.7 %. The run buries 130 Mt of organic carbon; with stagnant_depth = 0 (no stagnation) the basin floor gets 0.3-0.5 % TOC and the run buries 30 Mt. A few nodes reach 39 % (0.25 % of the deposit holds more than 15 %). The Cariaco Basin has 2-5 % TOC under water without oxygen below 300 m, at 30-140 cm/ka and 520 gC/m2/a (Riboulleau et al. 2011): the more carbon-rich mud of this run goes with its slower deposition. The basin is made up, not a copy of Cariaco.

Run (from `SedArch_Python_GUI_v2`):

```bash
python -m sedarch examples/44_silled_basin_source_rock/run.toml
```

The result is written to `examples/44_silled_basin_source_rock/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 44_silled_basin_source_rock` prints the measures to compare with the analog.
