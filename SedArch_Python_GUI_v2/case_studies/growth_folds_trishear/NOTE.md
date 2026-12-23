# Trishear growth folds: Sant Llorenc de Morunys and the Gafsa basin

**References.**
- Ford M., Williams E.A., Artoni A., Verges J., Hardy S. (1997). Progressive evolution of a fault-related fold pair from growth strata geometries, Sant Llorenc de Morunys, SE Pyrenees. *Journal of Structural Geology* 19, 413-441.
- Ahmadi R., Mercier E., Ouali J. (2013). Growth-strata geometry in fault-propagation folds: a case study from the Gafsa basin, southern Tunisian Atlas. *Swiss Journal of Geosciences* 106, 91-107.

**Set-up.** Both are 2.5-D sections across a cylindrical fold. The forelimb faces east and the hanging wall lies to the west.

- **Fold.** A blind thrust folds the cover by trishear (`profile = "trishear"`, apex angle, P/S). The buried layers fold at their own depth (`[structure] fold_layers`).
- **Sedimentation.** The base level is the sea-level curve. It rises at a set rate and is filled with sediment up to it, using `[[growth]]` below the base level. This follows Ford et al., who write that the sediment is "always filled to the top". The relief above the base level is diffused with `[hillslope]` at 0.1 m²/a.
- **Strata.** A pre-growth unit is laid down before the fault starts. The growth unit is a separate sediment class.
- **Tip position.** The papers' fault tip moves through the rock: it rises by P/S × slip × sin(dip) and here starts that far below the top of the pre-growth beds. SedArch counts the tip depth from the surface, and the surface rises with the base level. The builder therefore sets an effective P/S = P/S − rise / (slip · sin dip). Where the base level outruns the tip (effective P/S below 0, as in SLM_BL10 and GAFSA_HIGHSED), the tip keeps the mean of its depth below the surface over the run.

| run | set-up | paper |
|---|---|---|
| SLM_BL10 | ramp 20°, slip 1 m/ka for 1 Ma, apex 5°, P/S 2, base level 1.0 m/ka | Ford et al. Fig. 22c |
| SLM_BL04 | the same, base level 0.4 m/ka (just above the 0.34 m/ka uplift) | Fig. 23c |
| SLM_BL025 | the same, base level 0.25 m/ka (below the uplift) | Fig. 24c |
| GAFSA_REF | ramp 45°, slip 0.4 m/ka for 4.5 Ma (1.8 km), apex 30°, P/S 1.5, back-limb decay 1.5 km, base level 0.15 m/ka (endorheic, no eustasy) | Ahmadi et al. Figs 12-16 |
| GAFSA_RAMP25 | ramp 25° (crest uplift 0.17 m/ka) | Fig. 17: a low ramp buries the fold |
| GAFSA_HIGHSED | ramp 45°, base level 0.5 m/ka | both limbs buried |

Run and compare (from `SedArch_Python_GUI_v1`; about 0.5-1.5 min per run):

```bash
python case_studies/growth_folds_trishear/make_case.py
python -m sedarch case_studies/growth_folds_trishear/SLM_BL04/run.toml
python case_studies/growth_folds_trishear/compare_case.py
```

`compare_case.py` works on the section at mid-strike and on horizons every 200 ka (Sant Llorenc) or 500 ka (Gafsa). For each horizon it prints the steepest forelimb and back-limb dips. It also prints the growth strata on each limb and over the crest, the crest relief above the base level, and the horizons cut by the surface. It writes `comparison.png` per run (section plus a plot of dip against horizon age) and `comparison_all.png`.

## Results

Dips are the steepest over 100 m (Sant Llorenc) or 200 m (Gafsa). The first row of each run is the base of the pre-growth beds, and "top pre" is the top of the pre-growth beds.

| run | forelimb dip, base → top pre → top growth (°) | back-limb dip (°) | growth strata: back limb / crest / foreland (m) | crest vs base level | truncated horizons |
|---|---|---|---|---|---|
| SLM_BL10 | 10 → 10 → 0 | 3.5 → 0 | 841 / 732 / 999 | buried | none |
| SLM_BL04 | 66 → 62 → 59, 50, 37, 19 → 0 | 4 → 0 | 242 / 79 / 400 | buried | none |
| SLM_BL025 | 70 → 64 → 57, 54, 43, 26, 9 | 4 → 3 | 102 / 0 / 250 | +42 m, eroded | all, both limbs |
| GAFSA_REF | 55 → 53 → 51 … 7.5 | 22 → 5 | 650 / 0 / 675 | +55 m, eroded | all, both limbs |
| GAFSA_RAMP25 | 33 → 25 → 23 … 0 | 12 → 0 | 660 / 225 / 675 | buried | none |
| GAFSA_HIGHSED | 29 → … 0 | 20 → 0 | 2223 / 1514 / 2250 | buried | none |

**Sant Llorenc (Ford et al. 1997).**
- **Matches.** SLM_BL04 and SLM_BL025 reproduce the trishear growth geometry of Figs 23c and 24c.
  - The forelimb dips grade from about 65-70° in the pre-growth beds to flat at the top.
  - The growth strata thin onto the crest (79 m over the crest against 400 m in the foreland).
  - The synclinal hinge is rounded.
  - With the base level below the uplift (BL025), a fall line forms: the crest stands 42 m above base level, is stripped of growth strata, and every horizon is cut on both limbs.
- **Does not match.** SLM_BL10 (Fig. 22c) folds too little: 10° instead of steep-to-overturned pre-growth beds. With a 1.0 m/ka base level the surface outruns the tip (0.68 m/ka through the rock). A tip counted from the surface then stays about 840 m deep, and the folding spreads over 2 km.
- **Not reproduced: overturned beds.** The surface motion is vertical only, so the trishear profile cannot overturn beds.

**Gafsa (Ahmadi et al. 2013).**
- **Matches.** GAFSA_REF has the paper's limb geometry:
  - back limb 20-22° in the pre-growth beds (paper 10-25°);
  - forelimb 53-55° (paper about 50° in the pre-growth beds);
  - an emergent crest (+55 m) whose growth strata onlap the back limb and turn to toplap and erosional truncation near the crest (Fig. 16);
  - growth strata of 650-675 m off the fold (Segui 150-600 m, up to 1000 m in the basin).
- **Ahmadi's Fig. 17 contrast.**
  - GAFSA_RAMP25: with a 25° ramp the crest uplift (0.17 m/ka) barely beats the base level, and the fold stays buried under 225 m.
  - GAFSA_HIGHSED: with 0.5 m/ka sedimentation the whole fold is buried.
- **Does not match: forelimb dips through the growth strata.** In the model they fall steadily from 51° to 7.5° up-section. Ahmadi et al. measure one dip of about 54-55° from the base of the growth strata to the 150 ka pediments. That constant dip is their argument for hinge migration (kink-band kinematics). Trishear folds by limb rotation and so cannot give it. The case therefore reproduces the limb rotation that Ahmadi et al. argue against. That contrast is the paper's point, and it is the main lesson of the Gafsa case.

**Notes.**
- The growth fill follows the base level step by step. The growth cap of 1000 increments per step is reached in the Sant Llorenc runs (a warning only) because the surface is nearly flat.
- The back-limb width comes from `hw_decay`: 4 km by default for Sant Llorenc, 1.5 km for Gafsa to reach the 10-25° back limb.
