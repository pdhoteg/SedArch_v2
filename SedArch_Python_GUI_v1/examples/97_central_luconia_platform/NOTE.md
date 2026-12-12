# Central Luconia isolated platform

**Setting.** The validation case of CarboKitten: euphotic (1.8 m/ka, k 0.6 1/m) and oligophotic (0.8 m/ka, k 0.1 1/m) factories in the automaton and a pelagic factory (0.008 per ka per m of water) outside it, insolation 400 W/m2, breakdown 0.05 m/ka, settling half-life 0.1 ka and 2 m/yr transport (Li and AlKawai 2026, Table 9); a 500 ka pre-run grows a dome (top +45 m, radius 1 km, flanks 0.1, floor -70 m) under 30 + 30 sin(2 pi t / 200) m, then 4000 ka (15.48 to 11.48 Ma) under the sea level of Morley et al. (2021) and 150 m/Myr of subsidence; 70 x 50 cells of 100 m, periodic, 1 ka steps, the automaton every 4 ka.

**Nearest analog.** Middle Miocene platform of Central Luconia, offshore Malaysia (Cycle IV; Henglai et al. 2024, Mar. Petrol. Geol. 163, 106763): five zones, about 650 m of carbonate in well D, a platform of about 30 km2 that backsteps to a pinnacle and drowns about 12 Ma; CarboKitten reproduces five parasequences, the pinnacle and about 550 m (Hidding et al. 2026, Geosci. Model Dev. 19, 6207-6229, Fig. 7).

**What to check.** The log lists the three factories and ends with their volumes (euphotic 1.983, oligophotic 2.388, pelagic 4.859 km3) and the active layer: what the factories made plus what breakdown took back (9.231 + 7.527 km3) equals what settled plus what is loose at the end (16.757 + 0.0005 km3). check_examples.py compares the main run with Henglai et al. (2024) and CarboKitten (Hidding et al. 2026, Sect. 4): 551 m are laid at the centre from 15.48 to 11.48 Ma (CarboKitten about 550 m; Henglai about 650 m in well D); the platform top (water under 20 m) shrinks from 9.8 to 4.0 km2, so the margins backstep to a pinnacle as Henglai's seismic shows (their top is larger, about 30 km2, on a 35 km2 grid here); the top is exposed at the falls of the Morley curve (18 falls expose most of it, Henglai: five zones bounded by partly exposed intervals); the top is euphotic and oligophotic (0.44 and 0.47), the slope and basin pelagic (0.95), and the flanks reach 32 deg. The platform does not drown: it keeps up to the end (water 0 m at 11.48 Ma), while Henglai date the drowning to about 12 Ma and put it down to more tectonic subsidence there than under the other Luconia platforms, which the uniform 150 m/Myr of the published set-up leaves out. luconia.png shows the section through the centre (dominant factory in 20 ka packages, 1 Myr lines) and the sea-level curve. No number was tuned; the grid is coarser (100 m) and the steps longer (1 ka) than published.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/97_central_luconia_platform/run.toml
```

The result is written to `examples/97_central_luconia_platform/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 97_central_luconia_platform` prints the measures to compare with the analog.
