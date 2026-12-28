# Fan-delta collapse: slumps, debris lobes and turbidites

**Setting.** The river Meganitis lays gravel, sand and mud at a straight coast for 6000 years at constant sea level and builds a delta into 350 m of water. Every step of 50 years holds one strong earthquake (19 % g): ground steeper than 14.2 degrees (gravel), 9.2 (sand) or 15.2 (mud) fails; the debris stops on ground gentler than 2 degrees and the mud runs on as turbidity currents down to 0.3 degrees.

**Nearest analog.** The fan delta of the Meganitis river west of Aigio, Gulf of Corinth, Greece (Papatheodorou and Ferentinos 1997, Mar. Geol. 137, 287-304; Lykousis et al. 2009, Int. J. Earth Sci. 98, 807-822; Beckers et al. 2018, Nat. Hazards Earth Syst. Sci. 18, 1411-1425; Watkins et al. 2020, Basin Res., doi:10.1111/bre.12444).

**What to check.** Numbers of the run as given, at 6 ka. Slopes are means over the rows of the grid where the coast grew by 100 m or more; in brackets the slopes in front of the river.

| | Run | Nature |
|---|---|---|
| Delta front, first 150 m | 10.8 (12.1) degrees | 14 (Papatheodorou and Ferentinos 1997), 15-35 (Beckers et al. 2018) |
| Slope below it, to 250 m of water | 10.9 (12.6) degrees | 8 |
| Apron | 1.6 degrees | 2 |
| Plain along the river | 1.16 degrees | 1.1 |
| Thickness on the front | 65 m on average, at most 100 m | 40-60 m in the Holocene, in places over 100 m |
| Thickness on front and slope | 25 m on average, 4.2 m/ka | 3-5 m/ka on prodeltas of western Greece |
| Failed in one earthquake | 0.20 to 2.7 million m3, median 1.5 | 1995, off the Meganitis: 5 m over 0.2 km2, 1 million |
| Single scars | 1300 m3 to 2.6 million, median 96000; 92 % in the range of 1995 | 1995, four sites: 4000 to 3 million |
| Depth of the scars | 0.8 to 14 m on 80 % of the area, median 3.6, at most 31 m; half of the volume from more than 10 m | 5-6 m |
| Thickness of the lobes | 0.5 to 1.3 m on 80 % of the area, at most 3.3 m | 2-10 m |

- Of the 0.55 km3 of deposit 35 % lies on land, 10 % on the front, 22 % on the slope and 34 % on the apron and the floor. Nothing leaves the grid.
- The shore moves out by 750 m at the river and 510 m on average.
- SLOPE_FAILURE_MAP shows the scars at the shore and the lobes 1.5 to 5 km from it: the debris passes the slope, which is steeper than 2 degrees, and leaves gravel and sand on the apron while mud covers the slope.
- Without `[slope_failure]` the front stands at 26 degrees on average, up to 38, and 1 % of the deposit reaches the apron and the floor.

**What the run was given and what it shows.** Given: the angles at which ground fails, the 2 degrees where debris stops (so the apron) and the time in flood (so the slope of the plain). Shown: how much fails, the size of the scars, the thickness of the deposit and where it lies.

**Measured inputs.** Suspended load 60000 m3/a (class 40000 to 80000), bedload to suspended load 35:65, bed of 31.8 mm, 55.8 m wide, slope 1.1 degrees (Watkins et al. 2020, catchment 67). Sea floor: 8 degrees down to 250 m of water, then the 300 and 350 m contours of fig. 2a of Papatheodorou and Ferentinos (1997). Strength of the mud and earthquakes of 19-30 % g in 50 years (Lykousis et al. 2009).

**Assumed.** The river floods with 170 m3/s, which gives the measured width by the law of the program, for 4.7 hours a year, which lets it carry its load on the measured slope. A quarter of the suspended load is sand, mud is 0.02 mm. Friction angles of 35 (gravel) and 30 degrees (sand), and wet ground twice as heavy as under water. mud_with_sand 0.05, the dispersion, the grains of the older ground, the starting noise of 0.5 m, 0.3 degrees for the turbidity currents. No uplift, subsidence, waves or change of sea level.

**Against nature.**

- There is no break between a steep front and a gentler slope: mud and sand settle close to the shore, the mud stands up to 15.2 degrees, and in front of the river the upper slope steepens to nearly that (14.9 degrees over its first 500 m).
- The scars are uneven, not slabs of 5 m, and the lobes are too thin. The rule takes away all the ground above the critical slope; failure_depth only sets the depth over which the angle is averaged. The debris spreads until its surface has 2 degrees.
- The channel 40 m deep off the river mouth does not form: floods do not run on under water here.
- With 25 % g the sand fails at 3.4 and the gravel at 8.4 degrees, while the sea floor starts at 8: no delta grows, and 98 % of the supply ends on the apron and the floor. All ground above its angle fails in every earthquake, so only the low end of the expected acceleration can be used.
- With `submarine_only = true` the last cell of land cannot fail: a cliff of up to 48 degrees stays at the shore and a quarter less fails.
- In plan the shore lies between an arc and a triangle, nearer the arc (38 m off it and 54 m off the triangle, root mean square). The river draws it: without `[slope_failure]` it does the same (42 and 72 m).
- Thin mud reaches the north and south edges of the grid (at most 7 m), where it cannot leave.

| Run | Front, slope (degrees) | Shore, most (m) | Failed in a step, median (million m3) | Failed in all (km3) | On apron and floor (%) |
|---|---|---|---|---|---|
| **This run** | 10.8, 10.9 | 750 | 1.5 | 0.185 | 34 |
| No `[slope_failure]` | 25.9, 10.8 | 1100 | - | 0 | 1 |
| Angles without an earthquake: 35, 30, 25 | 21.1, 11.0 | 1000 | 0.43 | 0.055 | 10 |
| 25 % g: 8.4, 3.4, 6.9 | no delta | 0 | 4.6 | 0.543 | 98 |
| submarine_only = true | 16.6, 10.8 | 950 | 1.1 | 0.135 | 25 |
| Suspended load 40000 m3/a | 10.2, 10.7 | 700 | 1.1 | 0.137 | 37 |
| Suspended load 80000 m3/a | 10.7, 11.3 | 800 | 1.8 | 0.234 | 32 |
| In flood 1 day a year | 9.3, 12.1 | 900 | 2.4 | 0.292 | 53 |
| No dispersion | 11.2, 10.8 | 750 | 1.5 | 0.192 | 35 |
| failure_depth 0 | 10.3, 10.9 | 750 | 1.5 | 0.189 | 34 |
| Other starting noise | 10.8, 10.9 | 750 | 1.5 | 0.187 | 34 |
| An earthquake every 25 years | 10.5, 10.9 | 750 | 0.74 | 0.190 | 35 |
| An earthquake every 100 years | 10.9, 10.9 | 750 | 2.9 | 0.175 | 32 |
| Cells of 100 m | 9.8, 10.7 | 800 | 1.5 | 0.186 | 34 |
| Cells of 100 m, 10 % of the suspended load is sand | 9.5, 11.2 | 800 | 1.2 | 0.157 | 29 |
| Cells of 100 m, 50 % of the suspended load is sand | 9.1, 10.1 | 700 | 2.1 | 0.249 | 45 |

With 1 day in flood a year the plain is gentler, 0.73 degrees. Steps of 25 and 100 years change the bed by 3 and 5 % of the change of height, and by 2 % without `[slope_failure]`; another starting noise changes it by 4 %. The run takes about 15 minutes; with cells of 100 m it takes 2 minutes and gives nearly the same numbers.

Run (from `SedArch_Python_GUI_v2`):

```bash
python -m sedarch examples/40_fan_delta_collapse/run.toml
```

The result is written to `examples/40_fan_delta_collapse/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 40_fan_delta_collapse` prints the measures to compare with the analog.
