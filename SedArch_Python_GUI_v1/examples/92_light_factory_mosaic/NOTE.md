# Light-driven factory mosaic under a rising sea

**Setting.** Three carbonate factories grow by light (Bosscher and Schlager 1992: P = max_rate tanh(I e^(-k w) / I_k), with the default rates of Hidding et al. 2026: euphotic 0.5 m/ka and k 0.8 1/m, oligophotic 0.4 m/ka and 0.1 1/m, aphotic 0.1 m/ka and 0.005 1/m, I_k 60 W/m2, insolation 400 W/m2) where the automaton of Burgess (2013) lets them hold the node (5 x 5 square, survive 4-10, colonise 6-10, round-robin priority); a ramp deepens east at 0.3 % and the sea rises 0.05 m/ka for 200 ka; the platform has no sediment transport yet (the active layer comes later).

**Nearest analog.** The CarboCAT cellular-automaton carbonate model (Burgess 2013, Computers & Geosciences 53, 129-140) as rebuilt in CarboKitten (Hidding et al. 2026, Geosci. Model Dev. 19, 6207-6229), whose coastal strip on a 0.3 % slope builds a flat-topped platform that keeps up with the relative rise near the shore and drowns offshore.

**What to check.** The log lists the factories and the automaton and ends with the volume of each: euphotic 0.12, oligophotic 1.08, aphotic 0.55 km3 (1.76 km3 in all). check_examples.py solves the light ODE of each factory apart (scipy) and draws platform.png (a section with the dominant factory of each 5 ka package, the occupancy at the end, the water depth at the start and the end). In the first step each factory grows the ODE on the 13847 under-water nodes it holds and nothing elsewhere (largest difference 2.5e-8 m). The automaton leaves 0.47 of the nodes empty and shares the rest equally (0.17, 0.18, 0.18); a node changes hands in 0.46 of the moves, so no pattern lasts. Alone, each factory would keep up with the 0.05 m/ka rise down to its balance depth (euphotic 5.2 m, oligophotic 39.7 m); the mosaic grows at the mean of the factories weighted by their shares, which equals the rise at 26.4 m. The ramp shoals out to 25.7 m of starting water and deepens beyond: water 3.2 to 0.1 m in the first 5 m, 10.0 to 3.3 m at 5-15 m, 20.0 to 14.0 m at 15-25 m, 29.9 to 31.8 m at 25-35 m and 40.9 to 45.9 m beyond. The deposit holds euphotic carbonate only in the top 5 m (0.30 of it there), is mostly oligophotic at 5-25 m (0.69-0.77) and mostly aphotic offshore (0.72 at 35-47 m). With no transport yet, the shifting mosaic leaves pinnacles of up to 31 m; the active layer of the next phase will smooth them.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/92_light_factory_mosaic/run.toml
```

The result is written to `examples/92_light_factory_mosaic/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 92_light_factory_mosaic` prints the measures to compare with the analog.
