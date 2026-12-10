# Andaman Sea coast of Thailand, 2004 tsunami: what of the sheet survives

Source: Szczuciński 2012, *Nat Hazards* 60:115–133 (doi:10.1007/s11069-011-9956-8).
This paper followed the deposits for four years. It found that new soil mixes
the top ~10 cm, and that sheets of 1–2 cm could no longer be recognised after
one year. Sheets thinner than 10 cm will not be kept. As a result, run-up below
3 m leaves no record, and larger tsunamis record only about half of their
inundation.

The paper gives no transect profile. Instead, each run-up group of its Fig. 5
gets a forward run on a uniform plain. The module's preservation tool is then
applied to the result:

    python case_studies/thailand_preservation/run_thailand.py   (writes runs/, not kept)
    python -m sedarch.highEnergyEvents.preservation <run.toml> --mixing 0.02 0.05 0.10

Inputs and assumptions are listed in the docstring of `run_thailand.py`:
- The run-up height and inundation of each group are assumed, taken from the
  furthest deposits in Fig. 5.
- The water level at the shore is 1.31 × the run-up, the ratio from
  example 66.
- The source thickness is calibrated per group to the thickest measured sheet.

Measured values are read from Fig. 5.

| run-up group | source (mm/wave) | thickest (model / measured) | sheet ≥ 10 cm to, model | measured |
|---|---|---|---|---|
| < 3 m (2.5 m, 920 m) | 2.5 | 7.0 / 7 cm | none | none |
| 3–6 m (4.5 m, 1000 m) | 23.5 | 42.0 / 42 cm | 458 m (46 %) | ~410 m (41 %) |
| > 6 m (8 m, 1170 m) | 42.7 | 52.0 / 52 cm | 732 m (63 %) | ~580 m (50 %) |

Fraction of the inundation kept for mixing depths of 2 / 5 / 10 cm:
- < 3 m: 27 / 8 / 0 %;
- 3–6 m: 74 / 60 / 46 %;
- \> 6 m: 85 / 75 / 63 %.

The module reproduces both of the paper's conclusions: no record below 3 m
run-up, and roughly half the inundation recorded above it. It places the 10 cm
limit 50–150 m too far inland, because the model sheet thins landward more
slowly than the measured one, as also seen at Tamil Nadu (example 62).

A single common source does not work. It lays about 1 m of sand on the < 3 m
transect, so the source has to grow with the wave (2.5 → 43 mm per wave).

Sensitivity on the > 6 m transect, 10 cm limit:
- shore level 1.0 × run-up: 59 %;
- shore level 1.6 × run-up: 65 %;
- half the source: 44 %;
- twice the source: 75 %.

The same tool on examples 62 and 66 gives 75/59/44 % (Tamil Nadu) and
95/76/54 % (Kalpakkam; measured 95/77/56 %).

Not modelled:
- the ~50 m shore zone, where the tsunami eroded or bypassed sand (the model
  lays its thickest sand there);
- human disturbance (about 30 % of the sites);
- rain erosion in the first year (`--erosion` takes a fixed value).
