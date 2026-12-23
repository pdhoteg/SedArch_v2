# Orographic range: rain on the windward front, hillslope creep

**Setting.** The thrust range of example 34 (dip 30, 1 m/ka of slip, fault-bend fold) rises in a wind from the sea in the east; the rain (0.6 m/a of runoff at sea level) doubles every km of height and grows on slopes facing the wind, so the eastern front is wetter than the western back slope; rivers cut it by stream power and soil creep (hillslope diffusion, non-linear near a slope of 0.6) rounds the valley sides; the erosion and exhumation of each step are written as maps.

**Nearest analog.** ranges with a windward-lee rainfall contrast, such as the Southern Alps of New Zealand and the Olympic Mountains (Washington), at a small scale.

**What to check.** The log lists the orographic rain (gradient 1 per km, wind from 90 degrees, windward factor 20) and the hillslope diffusivity. Over 500 ka the EXHUMATION map (eroded thickness summed since the start; structure_analysis.py gives its mean along y = 5 km per km) is about twice as large on the eastern, windward front of the range (x = 5-6.5 km, mean about 85 m) as on its western back slope (x = 2.5-4 km, about 35 m); without the orographic rain the two are close (about 55 and 45 m). Hillslope creep moves about 0.3 km3 of ground into the valleys and onto the plains at the foot of the range (the hillslope row of the surface budget) and the fans at the foot of the eastern front (up to about 90 m) are thicker than the fill of the trough behind the range (up to about 75 m).

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/36_orographic_range_rain/run.toml
```

The result is written to `examples/36_orographic_range_rain/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 36_orographic_range_rain` prints the measures to compare with the analog.
