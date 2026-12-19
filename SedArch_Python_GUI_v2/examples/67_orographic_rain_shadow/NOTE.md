# Orographic rain shadow: a rising range under a moist west wind

**Setting.** A north-south range rises (up to 1 m/ka at the crest) between two coasts under a steady moist wind from the west; [landformDynamics.orographic] works out the rain in every sub-step from the surface with the linear model of Smith and Barstad (2004), with the atmosphere of their worked example, and adds it, for the tenth of the time the wind blows, to a background rain of 0.5 m/a; the rivers cut both flanks and carry the load to the two shelves.

**Nearest analog.** mid-latitude ranges across moist westerlies with a wet windward and a dry lee flank, such as the Olympic Mountains, the case of Smith and Barstad (2004); rain-shadow ranges in landscape models (Roe et al. 2003).

**What to check.** The log lists the orographic settings and ends with the landform-dynamics totals: the rivers erode 19.4 km3 and bring 17.9 km3 to the sea, and 5.0 km3 leaves over the open edges. check_examples.py adds the rain report and rain.png (surface and rain along the west-east profile). The rain peaks 10 km windward of the crest (2.78 m/a at x 40.5 km at the end; Smith and Barstad's Fig. 3b puts the peak of a 40 km wide ridge 11 km windward of the top), not on the crest: the forced ascent is felt upwind of the slope and the condensed water drifts downwind for some 15 km (wind 15 m/s times 1000 s). The peak grows with the range, from 2.01 to 2.78 m/a, as the model is linear in the height. Descent on the lee evaporates the cloud: from 12 km east of the crest (x 62.5 km) to the east coast the rain is 0, the 0.5 m/a background included, as on the dry north-east lee of the Olympic Mountains in the paper. Upwind of the range, over the western shelf, the rain is above the background (0.78 m/a at the west edge). The mean rain on the land is 1.98 m/a west of the crest and 0.37 m/a east of it, so the rivers erode 12.3 km3 from the windward flank and 7.1 km3 from the lee, and the western shelf gets 8.6 km3 of the deposit against 5.9 km3 in the east. The crest rises from 395 to 591 m (uplift 200 m in 200 ka) and stays at x 50.5 km: the divide does not move in this time. LD_RAIN maps the rain of each step and LD_DISCHARGE the drainage (up to 21 m3/s at the coast).

Run (from `SedArch_Python_GUI_v1`):

```bash
python -m sedarch examples/67_orographic_rain_shadow/run.toml
```

The result is written to `examples/67_orographic_rain_shadow/output/result.gridb`; open it in the GUI viewer. `python examples/check_examples.py 67_orographic_rain_shadow` prints the measures to compare with the analog.
