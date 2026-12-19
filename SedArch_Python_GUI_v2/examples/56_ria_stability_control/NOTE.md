# Ria stability control: steep valley walls and a tide, with the increments that keep the schemes stable

**Setting.** A drowned river valley with steep walls fills with river sand and mud, slope dispersion, soil creep and a 6 m tide that keeps the mud moving (critical velocity 0.07 m/s); [stability] diffusion_number = 0.2 takes the increments that keep slope and wave dispersion and hillslope diffusion at a number of 0.2 (the default keeps the explicit limit 0.25; below 0.2 a pit or a peak does not turn round), and cap_factor = 15 raises the cap of tidal passes from 2000 to 30000; the log ends with a table of what every explicit scheme needed and used.

**Nearest analog.** the rias of Galicia (NW Spain) and the drowned valleys of south-west England (Fal, Dart).

**What to check.** The run fills the ria: 77 % of the valley floor starts below sea level and 11 % is still below it after 80 ka, under 11.6 m of fill on average (up to 29 m). The log ends with the stability table: slope dispersion took at most 17 increments a step and reached a diffusion number of 0.191 (limit 0.25); 0.01 % of the ties between neighbours turned the other way round by more than 1 cm in one increment, at most 0.90 m; the tides needed up to 3553 passes, above their own cap of 2000 and under the raised cap of 30000; there is no warning. Delete the [stability] table and the run takes each scheme's own increments: dispersion 13 a step at most, the number reaches the limit 0.25 and 0.015 % of the ties turn round (at most 0.84 m), and the tides stop at 2000 passes in step 5 with mud still moving; the log warns about the tides. The valley fills a little differently (the surface differs by 0.31 m on average, up to 5 m where the river took another way). With --set stability.cap_factor=1 --set stability.on_limit='"stop"' the run stops after step 5, the first step the tides need more than 2000 passes, with a message naming the scheme, the step and the cap, and python -m sedarch ends with an error (the steps written stay in the result). The numbers are those of double precision; with SEDARCH_PRECISION=32 the tides need up to 22894 passes, without the table they stop at their cap in 3 steps (the first is step 4), and the run with the cap of 2000 stops after step 4.

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/56_ria_stability_control/run.toml
```

The result is written to `examples/56_ria_stability_control/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 56_ria_stability_control` prints the measures to compare with the analog.
