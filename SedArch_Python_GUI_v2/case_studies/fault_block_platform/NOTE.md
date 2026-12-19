# Carbonate platforms on a horst and a half-graben

Reference: Masiero I., Kozlowski E., Antonatos G., Xi H., Burgess P.
(2020). Numerical stratigraphic forward models as conceptual knowledge
repositories and experimental tools: an example using a new enhanced
version of CarboCAT. Computers & Geosciences 138, 104453.
doi:10.1016/j.cageo.2020.104453

## What the paper shows

The paper runs CarboCAT on an isolated horst (run 1) and on a
half-graben (run 2), each also with high sediment transport (runs 1b,
2b). It compares them with the conceptual models of Dorobek (2011),
Cross and Bosence (2008) and Leeder and Gawthorpe (1987). The set-up
(Tables 1-4, Fig. 7):
- 3 Myr on 200 m cells over 16 × 16.2 km;
- regional subsidence of 180 m/Myr;
- fault slip of 0.4 mm/yr (horst) and 0.6 mm/yr (half-graben), with a
  footwall uplift of 10 % of the hanging-wall subsidence;
- a 120 m eustatic cycle with a slow fall and a fast rise;
- siliciclastic pulses in the lowstands of the half-graben runs;
- reef, two platform-interior factories and a pelagic factory;
- wind and waves from the west, and synthetic seismic with a 30 Hz
  Ricker wavelet.

The comparison is qualitative. Each statement is turned here into a
measure on zones across the faults, within 4 km along strike of the
fault centres:

| | statement (paper, Sec. 2.2-2.3.1) |
|---|---|
| H-a | horst: reef grows preferentially on the windward (west) footwall crest |
| H-b | horst: highstand shedding of fine sediment into the leeward (east) basin |
| H-c | horst: the longest hiatuses are on the windward crest |
| H-d | horst: the inner platform is thicker than the crests (the crests fold the strata) |
| G-a | half-graben: strata thicken basinward, toward the hanging wall of F2 |
| G-b | half-graben: reef grows on the windward footwall crest of F1 |
| G-c | half-graben: reefs backstep toward the crest as the block rotates |
| G-d | half-graben: the windward basin stays thin; the graben holds the siliciclastics |
| G-e | half-graben: the longest hiatuses are on the crest |
| T-a | high transport: less platform accumulation, more resedimentation into the basin |
| T-b | high transport: subdued margin relief |

## Set-up (`make_case.py`)

- **Grid and time:** 200 m cells, 81 × 82 (16 × 16.2 km); 1500 steps of
  2 kyr (the paper: 1 kyr). x runs across the faults, west to east (the
  wind blows from the west), and y along them.
- **Faults:** kinematic normal `[[fault]]` traces dipping 60°, with an
  elliptical taper along strike.
  - Horst: F1 at x = 5 km (hanging wall west) and F2 at 11 km (hanging
    wall east); 0.4 m/ka; 20 km long.
  - Half-graben: F1 at 3.4 km and F2 at 15.2 km, both with the hanging
    wall to the west; 0.6 m/ka; 25 km long.
  - F2 of the half-graben is read from an interpreted fault polygon
    (`interpretation/faults.csv`).
  - Footwall uplift is 10 % of the hanging-wall subsidence.
- **Initial surface:** an early-extension surface 25 m deep, with a
  first throw of 35-45 m on each fault (Fig. 7a-b).
- **Sea level:** read from Fig. 7c. The cycle lasts about 222 kyr (212 kyr
  of fall and 10 kyr of rise) and runs from −115 to +5 m.
- **Factories:**

  | factory | rate | where |
  |---|---|---|
  | reef | 4.5 m/ka | wave energy above the threshold |
  | platform interiors 1 and 2 | 1.25 m/ka each | below the threshold |
  | pelagic (`[pelagic]`) | 0.08 m/ka | below 60-80 m |

  - All the shallow factories use the tropical depth window of SedArch;
    the paper's light curve is not listed.
  - The paper's two interior factories share a cell here, each at half
    the 2.5 m/ka rate; CarboCAT gives a cell one facies at a time.
  - The reef threshold of 4e4 J/m2 is scaled to SedArch's wave energy
    (× 1e-3). That is the energy that reaches the windward crest edge.
- **Waves:** `[[wave]]` from the west, 1 m high with an 8 s period.
- **Siliciclastics (half-graben only):** pulses read from Fig. 7d, up to
  2.3e7 m3/ka while the sea is below −60 m. They enter at five points on
  the north edge (`maps/entry.grid`).
- **Other processes:** slope failure with turbidity currents; karst on
  the exposed platform tops (0.02 m/ka); facies classes, a sequence and a
  budget table; synthetic seismic on the dip line (Table 4 velocities and
  densities) and three wells.
- **Transport:** the high-transport run (2b) multiplies the dispersion
  (0.05 m2/ka) and the wave transport (0.05) by 5. This stands in for
  the paper's raising of the transportable fraction from 0.4-0.85 to
  0.9-0.95.

| run | structure | transport | siliciclastics | paper |
|---|---|---|---|---|
| H1_horst | horst | low | no | run 1 |
| HG2_half_graben | half-graben | low | yes | run 2 |
| HG2b_high_transport | half-graben | × 5 | yes | run 2b |

Run 1b (horst, high transport) is not built.

## Results (`compare_case.py`)

Mean deposit, final top and exposure time per zone (y within 4 km of
the fault centres):

| run | zone | deposit (m) | top (m) | exposed (kyr) | reef part |
|---|---|---|---|---|---|
| H1 | west basin | 1030 | −73 | 1610 | 0.08 |
| H1 | west crest | 460 | −22 | 2710 | 0.63 |
| H1 | inner platform | 485 | −19 | 2751 | 0.07 |
| H1 | east crest | 463 | −23 | 2654 | 0.00 |
| H1 | east basin | 1028 | −102 | 1219 | 0.00 |
| HG2 | windward basin | 1580 | −111 | 940 | 0.18 |
| HG2 | crest F1 | 616 | −17 | 2706 | 0.65 |
| HG2 | upper dip slope | 769 | −71 | 1873 | 0.00 |
| HG2 | lower dip slope | 688 | −519 | 417 | 0.00 |
| HG2 | graben | 1124 | −544 | 283 | 0.00 |
| HG2b | windward basin | 1612 | −79 | 1506 | 0.85 |
| HG2b | crest F1 | 611 | −22 | 2633 | 0.85 |
| HG2b | upper dip slope | 796 | −44 | 2063 | 0.03 |
| HG2b | lower dip slope | 1053 | −154 | 890 | 0.00 |
| HG2b | graben | 1407 | −261 | 468 | 0.00 |

| statement | H1 | HG2 | HG2b | measure |
|---|---|---|---|---|
| H-a | yes | | | reef part of the deposit: 0.63 on the west crest, 0.00 on the east crest |
| H-b | **no** | | | highstand deposit (sea above −20 m): east basin 147 m, west basin 274 m |
| H-c | **no** | | | exposure 2710 kyr on the west crest, 2751 kyr on the inner platform |
| H-d | yes | | | inner platform 485 m, crests 460-463 m |
| G-a | | **no** | yes | HG2: graben 1124 > upper dip slope 769 > lower dip slope 688 m |
| G-b | | yes | **no** | HG2b: windward basin and crest both 0.85 reef |
| G-c | | yes | yes | mean x of the reef: 4.5 → 4.2 km (HG2), 4.8 → 4.6 km (HG2b) |
| G-d | | **no** | **no** | windward basin thicker than the graben; siliciclastics not in any zone |
| G-e | | yes | yes | crest F1 exposed longest |
| T-a | | | **no** | platform (crest + upper dip slope) 1407 against 1385 m; reworked part of the graben 0.41 against 0.44 |
| T-b | | | yes | crest-to-graben relief 239 m against 527 m |

## What the case shows

- **Wind sets the reef on the horst.** Reef forms on the windward crest
  only (H-a). The inner platform keeps up with the crests and ends
  slightly thicker (H-d).
- **The half-graben rotates as in the conceptual model.**
  - Reef sits on the crest of F1 and backsteps toward it by about
    0.3 km in 3 Myr (G-b, G-c).
  - The crest is exposed longest (G-e).
  - The dip slope drowns from the fault outward. The graben ends 540 m
    deep in run 2, with strata diverging toward F2 (`comparison_all.png`).
- **High transport subdues the relief.** Run 2b halves the
  crest-to-graben relief (239 against 527 m, T-b). It fills the lower
  dip slope and the graben (1053 and 1407 m against 688 and 1124 m),
  which gives the basinward thickening of G-a.

## Limitations

- **The siliciclastics stay at their entry points.** All 19.4 km3 is
  deposited, but 75 % stays within 1.2 km of the north edge, in piles up
  to 1.6 km thick, and almost none reaches the measured zones. G-d fails
  for this reason, and run 2 has no siliciclastic-pelagic alternations
  in the graben.
  - The low dispersion that keeps the carbonate platform in place also
    keeps the clastics in place. CarboCAT moves them with their own
    diffusion and event-based flows.
  - Spreading them would need a separate transport for sediment 5, for
    example a channel or a higher dispersion for that grain size only.
- **The windward basin is not thin (G-d).** It lies on the hanging wall
  of F1 and subsides 1 km. On the open west edge, reef and the interior
  factories keep it shallow, so it holds 1580-1612 m of carbonate. In the
  paper it stays starved.
- **No leeward highstand shedding (H-b).**
  - The dispersion here is symmetric. The waves move sediment, but
    they carry little of the highstand production off the east crest.
  - The west basin receives more because the windward reef and its
    talus lie on that side.
  - CarboCAT has wind-driven currents that carry suspended fines
    downwind; SedArch has no such current here.
- **Exposure barely varies on the platform (H-c).** Every platform-top
  zone stands above the sea for 2650-2750 of the 3000 kyr. The sea falls
  for 212 kyr of every 222 kyr cycle. The footwall uplift (10 % of the
  throw) adds little, so the inner platform, which keeps up, is exposed
  as long as the crest.
- **High transport does not reduce the platform (T-a).** Five times the
  dispersion and wave transport raises the reef share on the windward
  side (0.85 against 0.18-0.65): the waves rework the reef there. It
  does not take volume off the platform top. The paper's change acts on
  the fraction of each factory's production that can move. Here the
  multipliers act on transport rates that stay small compared with
  production of 1.25-4.5 m/ka.
- **The step is 2 kyr**, against 1 kyr in the paper. Run 1b is not
  built.

## Files

- `make_case.py`: builds the three runs, `maps/` (initial surfaces,
  siliciclastic entry points), `curves/` (sea level, pulses, energy and
  dispersion curves) and `interpretation/faults.csv`.
- `run_case.py`: builds, runs and compares. Each run takes 7.5-10.5 h on
  one thread.
- `compare_case.py`: the tables above, `comparison.png` per run (dip
  section coloured by facies, chronostratigraphic diagram, zone
  measures) and `comparison_all.png`.
- Each `<run>/output/` also holds the reservoir grid and layer table
  (`model.grdecl`, `model.csv`), the synthetic dip line
  (`dip_line.sgy`), three wells (`.las`), `sequence.csv` and
  `budget.csv`.
- `result.gridb`, `result_1500.ckpt`, `model.grdecl` and `model.csv`
  are not in the repository (0.2-1.6 GB each);
  `python case_studies/fault_block_platform/run_case.py` rebuilds and
  reruns the case.
