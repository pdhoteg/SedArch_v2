# Sobrarbe Deltaic Complex (Ainsa basin) — delta against a growing anticline

References:
- Rodriguez-Salgado P., Frascati A., Falivene O., Arbues P., Lopez-Blanco
  M., Poppelreiter M. (2015). Stratigraphic forward modelling of the
  Sobrarbe Deltaic Complex (Eocene, Ainsa Basin, Spain). IAS meeting
  abstract (DIONISOS model).
- Setting: Dreyer T. et al. (1999), Sedimentary Geology 127, 127-169.

## What the paper shows

The model is 16 × 32 km, long axis N150, from 42.35 to 41.5 Ma (170 steps
of 5 kyr). The delta complex is regressive, NW-prograding and up to
800 m thick.
- **Grain size:** from coarse sand in the upper delta plain to clay and
  marl in the prodelta, with nummulite banks.
- **Sea level:** eustasy with astronomical cycles.
- **Subsidence:** taken from backstripped isochores.
- **The Boltana anticline** grows in the basin; its crest gets no
  sediment.
- **The thickest fill** is in the Coscollar syncline.
- **Along the dip section** the fill is about 370 m at the entry and
  850 m in the syncline. It is zero on the anticline and about 450 m in
  the distal basin.

## Set-up (`make_case.py`)

- **Grid:** 250 m cells, 32 km along N330 (x from the SE entry) × 16 km
  across. 170 steps of 5 kyr.
- **Initial surface:** a shelf at −20 m at the entry, a slope into the
  Coscollar syncline (km 13, −450 m), and the basin beyond (−500 m). The
  anticline starts as a low swell with its crest at about −200 m.
- **Subsidence:** a `[[tectonics]]` map rising from 0.30 m/ka at the
  entry to 0.55 m/ka at the syncline, then 0.40-0.45 m/ka beyond.
- **Anticline:** a kinematic detachment fold (`[[fault]]` with profile
  `detachment_fold`). It has 0.5 m/ka of shortening, a 2 km detachment and
  a 3 km half width, and an elliptical taper on an 18 km trace. It sits
  in the no-deposit ellipse of the paper's Fig. 1.
- **Supply:** 300 km3/Myr of grains and pores, entering over the first
  km at the SE side. The split is coarse sand 0.05, medium sand 0.12,
  fine sand 0.18, silt 0.25 and clay 0.40.
- **Nummulite banks:** grow in place (0.4 m/ka between −80 and 0 m) and
  are shut down by clastic input.
- **Sea level:** 405 and 100 kyr cycles of 12 and 6 m, since the Miller
  et al. (2005) curve is nearly flat over this interval.
- **Dispersion:** factor 40 m2/ka, with a level curve: 1.5 above the sea,
  1 down to −10 m, then 0.8 / 0.5 / 0.3 / 0.2 at −40 / −100 / −300 /
  −1000 m.

| run | change |
|---|---|
| REF | as above |
| NO_FOLD | no anticline growth (only the initial swell) |
| FLAT_SL | constant sea level |
| HIGH_SUPPLY | supply × 1.5 |

## Calibration

| version | dip 1.5 / 12 / 24 / 31 km (m) | thickest (m) |
|---|---|---|
| paper | 370 / 850 / 0 / 450 | 800 |
| v1: weak deep-water spreading, 240 km3/Myr | 435 / 664 / 0 / 88 | 683 |
| v2: the level curve above, 240 km3/Myr | 281 / 567 / 0 / 256 | 596 |
| v3: the level curve above, 300 km3/Myr (adopted) | 340 / 678 / 0 / 326 | 706 |

**v1 to v2:** the stronger spreading below −40 m carried the prodelta to
the distal basin (88 → 256 m). The fixed volume then left the whole
section thinner. **v2 to v3:** the supply was raised by 25 % to restore
the thickness.

## Results (`compare_case.py`)

| measure | paper | REF | NO_FOLD | FLAT_SL | HIGH_SUPPLY |
|---|---|---|---|---|---|
| dip 1.5 km (m) | 370 | 340 | 337 | 337 | 461 |
| dip 12 km, syncline (m) | 850 | 678 | 660 | 680 | 866 |
| dip 24 km, anticline crest (m) | 0 | 0 | 173 | 0 | 136 |
| dip 31 km, distal (m) | 450 | 326 | 313 | 327 | 506 |
| thickest (m) | 800 | 706 | 686 | 707 | 903 |
| deposit volume (km3) | — | 229 | 230 | 229 | 319 |

REF grain-size belts along the dip section (largest share and where):

| class | model | paper |
|---|---|---|
| coarse sand | 0.36 at 5.2 km | up to 0.5, entry |
| medium sand | 0.42 at 8.8 km | up to 0.33, proximal |
| fine sand | 0.38 at 12.0 km | up to 0.4, delta front |
| silt | 0.66 at 21.2 km | up to 0.45, mid basin |
| clay | 0.99 at 31.2 km | up to 1, distal |

Nummulites peak at 0.35, at 4.8 km on the shelf.

## What the case shows

- **Anticline:** the growing anticline keeps its crest bare on the dip
  line, and the fill is thickest in the syncline in front of it, as in
  the paper. Without growth (NO_FOLD) the crest is buried under 173 m.
  The crest is not fully bare off the dip line: 157 m mean, 392 m at
  most.
- **Grain size:** the belts fall in the right order and places, from
  coarse sand at the entry to clay in the distal basin.
- **Thickness:** REF is 8-25 % too thin along the section, and the
  thickest point is 706 m against 800 m. HIGH_SUPPLY (450 km3/Myr)
  overshoots and buries the crest. The paper's thicknesses lie between
  the two; about 350 km3/Myr would match them.
- **Sea level:** the 12 + 6 m cycles change nothing (REF = FLAT_SL to
  within 3 m). The delta builds into water hundreds of metres deep, so
  the supply and the fold set the architecture, not eustasy. This agrees
  with the paper's reading of a tectonically driven complex.

## Files

- `make_case.py`: builds the four runs, `maps/` and `curves/`.
- `run_case.py`: builds, runs and compares.
- `compare_case.py`: the tables above, `comparison.png` per run and
  `comparison_all.png`.
- `<run>/output/result.gridb` is not in the repository (over 50 MB); `python case_studies/sobrarbe_delta/run_case.py` rebuilds and reruns the case.
