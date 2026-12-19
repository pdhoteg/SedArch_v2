# Gulf of Lions Plio-Quaternary shelf — validation case

Reference: Leroux E., Rabineau M., Aslanian D., Granjeon D., Droz L.,
Gorini C. (2014). Stratigraphic simulations of the shelf of the Gulf of
Lions: testing subsidence rates and sea-level curves during the
Pliocene and Quaternary. *Terra Nova* 26, 230-238. doi:10.1111/ter.12091

The paper simulates the shelf on seismic profile LRM18 from the Messinian
erosion surface (5.32 Ma) to the present with a stratigraphic forward
model, in 10 ka steps. It tests subsidence histories and sea-level curves
against the observed clinoforms. This case builds the same experiment in
SedArch and compares the result with the observations from the paper.
It also checks whether SedArch reaches the same conclusions.

## What the paper observes and concludes

- From the Early Pliocene to the Quaternary the shelf changes from
  prograding (offlap breaks descending seaward) to prograding-aggrading
  (offlap breaks rising seaward). The change happens at about 2.6 Ma.
- This change is reproduced with a **constant** tilt subsidence of about
  250 m/My at 70 km from the coast, hinged 13 km landward. Accelerating
  the subsidence by more than 100 m/My after 2.6 Ma does not fit.
- The Haq et al. (1987) sea-level curve gives a segmented offlap-break
  trajectory. A δ18O-derived curve (Lisiecki & Raymo 2005) gives a
  continuous one, as observed.
- Sand is concentrated at the shelf break.
- The authors' model did not reproduce the Early Pliocene clinoforms
  well: the simulated offlap breaks were too deep.

## Set-up (`make_case.py`)

| item | value |
|---|---|
| grid | 5 km wide strip along the profile, km 0-100 from the coast, 500 m cells (201 x 11) |
| time | 5.32 Ma to present, 532 steps of 10 ka |
| initial surface | Messinian surface digitized from the paper (depth today), restored by removing the tilt subsidence, then made monotonically seaward-deepening (isotonic fit) |
| subsidence | tilt map (x + 13)/83, 250 m/My at km 70 (scenario A); B scenarios accelerate after 2.6 Ma |
| sea level | `orbital`: schematic 41 ka cycles, amplitude growing to 40 m, mean falling to -45 m, then 100 ka cycles to -120 m after 0.9 Ma; `haq`: schematic third-order curve with five highs and five lows |
| supply | three grain classes (sand 0.25 mm 20 %, silt 0.03 mm 40 %, clay 0.004 mm 40 %) added at the river mouth (km 0-0.5) as growth sources |
| flux | `section`: Plio-Quaternary area of the profile (km 0-68) x 5 km: 74 / 53 / 95 km³/My for 5.32-3.7 / 3.7-2.6 / 2.6-0 Ma; `paper`: the paper's 18 / 28 / 95 km³/My |
| transport | dispersion, strong in shallow water and weak in deep water (`curves/disp_level.toml`) |
| substrate | a fourth, nearly immobile class so the Messinian surface is not eroded |

Scenarios:

| scenario | subsidence (m/My at km 70) | sea level | flux |
|---|---|---|---|
| A_orbital | 250 constant | orbital | section |
| A_haq | 250 constant | haq | section |
| A_orbital_paperflux | 250 constant | orbital | paper |
| B1_orbital | 200, then 300 after 2.6 Ma | orbital | section |
| B2_orbital | 100, then 400 after 2.6 Ma | orbital | section |
| B3_orbital | 0, then 300 after 2.6 Ma, 665 after 1.5 Ma | orbital | section |

Simplifications, compared with the paper:

- The model is a 2D strip, not the full gulf, so the supply is
  calibrated on the area of the section.
- No compaction. The observed depths are depth-converted, not decompacted.
- Both sea-level curves are schematic reconstructions. They are not the
  published data series.
- The river discharge is not modelled. Transport is a depth-dependent
  dispersion.

## Running

```bash
python case_studies/gulf_of_lions/run_case.py
```

This builds the maps, curves and run files, runs the six scenarios in
parallel, and prints the measures. It writes
`<scenario>/output/comparison.png` and `comparison_all.png`.
To compare existing results only, run `compare_case.py`.

## Results

Observed values are from the paper's Fig. 3 (offlap breaks after
Rabineau 2001 and Duvail et al. 2005). Positive depth misfit means the
simulated break is deeper.

| measure | observed | A_orbital | A_haq | A_paperflux | B1 | B2 | B3 |
|---|---|---|---|---|---|---|---|
| offlap breaks matched within 1.5 km | 22 | 19 | 18 | 18 | 19 | 18 | 20 |
| break depth misfit, mean / rms (m) | — | -3 / 113 | -29 / 121 | -65 / 125 | +34 / 118 | +136 / 163 | +312 / 385 |
| shelf break at 3.7 Ma (km) | 27.0 | 28.0 | 29.0 | 8.5 | 29.0 | 32.0 | 37.0 |
| shelf break at 2.6 Ma (km) | 39.0-45.2 | 36.0 | 32.0 | 30.5 | 38.5 | 46.0 | 57.0 |
| shelf break today (km) | 64.2 | 53.0 | 50.5 | 51.0 | 53.0 | 52.0 | 45.0 |
| 3.7 Ma horizon, depth misfit mean / rms (m) | — | +40 / 90 | +40 / 91 | +380 / 468 | +41 / 81 | +46 / 90 | +71 / 127 |
| 2.6 Ma horizon, depth misfit mean / rms (m) | — | +33 / 81 | +32 / 125 | +134 / 293 | +34 / 56 | +53 / 155 | +141 / 207 |
| trajectory 5.3-2.6 Ma (m/km, + = descending) | +7.8 | +6.3 | +6.8 | +4.2 | +8.5 | +12.7 | +16.8 |
| trajectory 2.6-0 Ma (m/km, - = rising) | -21.0 | -18.1 | -16.2 | -14.0 | -28.3 | -91.4 | +61.3 |
| longest shelf-break stall (ka) | — | 420 | 600 | 680 | 590 | 890 | 1870 |
| sand fraction shelf / break / slope | sand at break | 0.45 / 0.50 / 0.16 | 0.49 / 0.46 / 0.08 | 0.44 / 0.53 / 0.20 | 0.45 / 0.50 / 0.16 | 0.46 / 0.49 / 0.14 | 0.42 / 0.44 / 0.07 |
| thickness at km 10 / 30 / 50 (m) | 825 / 1120 / 1523 | 891 / 1219 / 1448 | 895 / 1248 / 1485 | 884 / 1213 / 1433 | 882 / 1213 / 1441 | 863 / 1199 / 1422 | 822 / 1157 / 1267 |

## What the case shows

**Reproduced:**

- **The change in stacking pattern with constant subsidence.** A_orbital
  has a seaward-descending trajectory before 2.6 Ma (+6.3 m/km against
  +7.8 observed) and a rising one after (-18.1 against -21.0). Subsidence
  is constant in this scenario. The mean depth misfit of the offlap
  breaks is -3 m (rms 113 m), and the shelf break at 3.7 Ma is within
  1 km of the dated position.
- **Strong subsidence acceleration fails.**
  - B2 (+300 m/My after 2.6 Ma) makes the Quaternary trajectory rise
    four times too steeply.
  - B3 makes it descend.
  - Both move the 2.6 Ma break too far seaward and make the break depth
    misfit grow to +136 and +312 m.
  - The mild acceleration of B1 (+100 m/My) is still acceptable. Its
    Quaternary trajectory is a little too steep (-28 against -21 m/km).
  - This is the paper's threshold.
- **Sea-level curve and trajectory shape.** The Haq-type curve gives a
  more segmented trajectory than the orbital curve: the longest stall of
  the shelf break is 600 ka against 420 ka. It also fits the 2.6 Ma
  break position worse (32 against 36 km).
- **Sand at the shelf break.** The sand fraction peaks at or near the
  shelf break and falls sharply on the slope.
- **Thickness.** Plio-Quaternary thickness at km 10, 30 and 50 is within
  10 % of the observed values.

**Possibly better than the published simulation:**

- The paper reports that its Early Pliocene offlap breaks were too deep.
  Here the Early Pliocene breaks (x < 15 km) are 64 m too deep with the
  orbital curve and 39 m with the Haq-type curve, and the clinoform
  geometry of the first 15 km follows the observed breaks closely
  (figure, lower left).
- This case cannot show that SedArch performs better. The other model
  was not run here, and the paper gives no number for its misfit.

**Not reproduced or uncertain:**

- **Late Quaternary progradation is about 11 km short.** The simulated
  shelf break today is at 53 km, against 64 km observed. The likely
  cause is the supply: the Quaternary flux is measured on the section
  only to km 68, while the model also builds the slope beyond it.
- **The paper's own fluxes do not fit a 5 km strip.** With 18-28
  km³/My before 3.8 Ma, the shelf break at 3.7 Ma is at 8.5 km instead
  of 27. The paper's fluxes are for its own model domain, not for a
  section strip.
- **The sea-level curves are schematic.** A run with the published δ18O
  stack would make the trajectory comparison direct.

## Files

- `make_case.py`: builds the maps, curves and run files from the
  digitized observations.
- `run_case.py`: builds, runs and compares.
- `compare_case.py`: computes the measures and draws the figures.
- `maps/`, `curves/`, `<scenario>/run.toml`: generated inputs.
- `<scenario>/output/`: results and `comparison.png`.
- `comparison_all.png`: all trajectories side by side.
