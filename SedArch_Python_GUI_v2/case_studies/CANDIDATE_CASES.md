# Validation case studies: built cases and candidates

One list of published case studies and open datasets for validating SedArch
against real or benchmark stratigraphy. Update the status table when a case
is built.

| case | reference | status | folder |
|---|---|---|---|
| A | Leroux et al. 2014, Terra Nova 26:230 — Gulf of Lions Plio-Quaternary shelf | built | `gulf_of_lions/` |
| B | Rabineau et al. 2005, Mar. Pet. Geol. 22:775 — Gulf of Lions last 500 ka | built | `gulf_of_lions_500ka/` |
| C | Boyden, Stocchi & Rovere 2023, ESurf 11:917 — Madagascar Last Interglacial reef | built | `madagascar_reef/` |
| D | Laurent et al. 2020, Mar. Geol. 429:106334 — Congo deep-sea fan | built | `congo_fan/` |
| E | Masiero et al. 2020, Comput. Geosci. 138:104453 — fault-block carbonate platforms | built | `fault_block_platform/` |
| F | Ford et al. 1997, J. Struct. Geol. 19:413 (Sant Llorenç de Morunys); Ahmadi et al. 2013, Swiss J. Geosci. 106:91 (Gafsa) — trishear growth folds | built | `growth_folds_trishear/` |
| G | Collignon et al. 2016, ESPL 41:1521 — Zagros fold growth, wind gaps and drainage | built | `zagros_wind_gaps/` |
| H | Rodriguez-Salgado et al. 2015 (IAS abstract) — Sobrarbe delta against a growing anticline (Ainsa basin) | built | `sobrarbe_delta/` |
| I | Clevis 2003 ch. 4; Chanvry et al. 2018 — Tremp-Graus thrust-top basin | built | `thrust_top_basin_tremp/` |
| J | Clevis et al. 2004, Sedimentology 51:809 — foreland fans and axial delta | built | `foreland_fans_axial_delta/` |
| K | Heckenbach et al. 2024, Tektonika 2(2):33 — Dead Sea Fault bends | built | `dead_sea_pullapart/` |

## Candidate review

This review (2026-12-05) picked **Laurent et al. (2020), a DionisosFlow model of the Late Quaternary Congo deep-sea fan**, as the best next case after the Gulf of Lions; it is now built (case D). Of all the Dionisos papers found, it is the only one confirmed to publish, in an open author PDF, every number needed to rebuild the run: grid, time step, two grain sizes with diffusion coefficients, supply, discharge and a sea-level curve. It also publishes dated, decompacted volumes to match ([Archimer](https://archimer.ifremer.fr/doc/00646/75800/76723.pdf)). Two non-Dionisos cases also have inputs you can download, which makes them the most reproducible model-to-model checks:

- **Ding et al. (2019)**, a synthetic pyBadlands margin with thermal subsidence and sinusoidal sea level, with inputs on GitHub ([GMD](https://gmd.copernicus.org/articles/12/2571/2019/)).
- **CarboCATLite / CarboKitten**, open carbonate codes that use prescribed fault-block subsidence maps and Bosscher–Schlager production–depth curves ([GitHub](https://github.com/MindTheGap-ERC/CarboCATLite); [GMD](https://gmd.copernicus.org/articles/19/6207/2026/)).

The strongest Dionisos carbonate targets need library access before they can be rebuilt. These are Mururoa (2D, 1.8 Ma), Tahiti (3D, deglacial, IODP 310 cores) and the Great Bahama Bank (2D, 1.7 Ma, ODP 166 cores). Their production curves, subsidence and diffusion coefficients are only in paywalled full texts. Two tier-1 items, both now built:

- **Rabineau et al. 2005** (case B): the open PROMESS1 borehole data on PANGAEA and the Spratt & Lisiecki sea-level stack make it a fully constrained case.
- **Boyden et al. 2023** (case C): reproducible, but weakly constrained by observations, because it has no boreholes or seismic.

Sources: literature search of 2026-12-05. **Full text was read only for:**
- Laurent 2020
- Boyden 2023
- Ding 2019 (article page)
- Salles et al. 2018 PLOS ONE (PMC)
- CarboKitten 2026 (GMD page)

Data landing pages were read for PROMESS1, IODP 313/325, TDB-12-1, SAFL Delta Basin-2, LR04, Spratt & Lisiecki and Miller 2020. Everything else comes from abstracts, search snippets or reference lists, and is marked as such. HAL, Wiley, ScienceDirect and ResearchGate blocked most full-text fetches, so parameter tables for most Dionisos papers are still to be obtained. No data files were downloaded. All data are given as links, and downloading any of them needs your permission.

## Rebuildability, not prestige, decides the ranking

The ranking scores each case on two axes:

- **Rebuildability:** whether the published inputs are enough to set up a SedArch run without guessing. The inputs are initial surface, subsidence or flexure, sea level, supply by grain size, transport coefficients and production–depth curves.
- **Quantitative comparability:** whether the observations are numbers that can be compared cell by cell or as integrated values. Examples are dated horizon volumes, thicknesses, core facies at depth and shoreline or shelf-edge trajectories.

A famous study with unpublished inputs ranks below a synthetic run with a GitHub input deck.

The verification column uses these codes:
- **FT:** read in full text, or on a full article page, in the notes.
- **DATA:** data landing page confirmed.
- **ABS:** abstract, snippet or bibliographic record only.
- **MEM:** cited from background knowledge in the notes, with no link verified.

### Tier 1: Rebuild now from open sources

| Rank | Case and model | Citation / DOI | Open access | Setting, age, scale | Inputs published | Observations to match | Verified | Status |
|---|---|---|---|---|---|---|---|---|
| 0 | Gulf of Lions Plio-Quaternary, Dionisos | Leroux et al. 2014, *Terra Nova* | n/a | Gulf of Lions shelf–slope | (in project) | (in project) | n/a | **DONE (case A)** |
| 1 | Gulf of Lions last 500 ka, Dionisos + PROMESS1 data | Rabineau et al. 2005, *MPG*; data PANGAEA.484690 and related | Data CC-BY ([PANGAEA](https://doi.pangaea.de/10.1594/PANGAEA.484690)) | Shelf to upper slope, 0–500 ka, 2D strip or 3D | Sea level: Spratt & Lisiecki 2016 ([CP](https://cp.copernicus.org/articles/12/1079/2016/)). Subsidence: hinge-type tilt | PRGL1-4 300 m borehole: 143 ¹⁴C ages, 1392 carbonate points, logs, palaeomagnetics | DATA (paper not re-read in these notes) | **DONE (case B)** |
| 2 | Congo deep-sea fan, DionisosFlow | Laurent et al. 2020, *Mar. Geol.* 429:106334, [10.1016/j.margeo.2020.106334](https://doi.org/10.1016/j.margeo.2020.106334) | [Archimer PDF](https://archimer.ifremer.fr/doc/00646/75800/76723.pdf) | Passive-margin deep-sea fan, 210 ka–0, 1,383 × 468 km, 6 km cells | All numeric: 5 kyr step; sand 0.2 mm and mud 0.004 mm with diffusion coefficients; Qs 37 ± 5 km³/kyr; Qw 41,000 m³/s; LR04 / Spratt & Lisiecki sea level; flexure, no tectonic subsidence | Cycle volumes A–D (1,996 / 1,097 / 3,446 / 962 km³; 7,500 km³ total); fan length and width; avulsion positions | **FT** | **DONE (case D)** |
| 3 | Synthetic source-to-sink margin, pyBadlands | Ding et al. 2019, *GMD* 12:2571, [10.5194/gmd-12-2571-2019](https://doi.org/10.5194/gmd-12-2571-2019) | [GMD](https://gmd.copernicus.org/articles/12/2571/2019/); inputs on [GitHub](https://github.com/XuesongDing/GMD-models) | Synthetic, 30 Myr, 300 × 200 km at 0.5 km | Initial profile; McKenzie thermal subsidence; three 10 Myr sea-level cycles; 2 m/yr rain; full input deck | Shoreline and shelf-edge trajectories; five cross-sections; flux every 0.5 Myr | **FT** | Model-to-model |
| 4 | SW Madagascar LIG fringing reef, DionisosFlow | Boyden, Stocchi & Rovere 2023, *ESurf* 11:917, [10.5194/esurf-11-917-2023](https://doi.org/10.5194/esurf-11-917-2023) | [ESurf](https://esurf.copernicus.org/articles/11/917/2023/) | Stable-margin reef, 400 ka–0, 18 × 5 km at 50 m | Production maxima; depth curves (Fig. 2); time steps; three GIA sea-level scenarios; erosion rates. Diffusion coefficients in Tables 1/3 only | Reef flat +2.1 m; 3.1 m calcarenite | **FT** | **DONE (case C)** |
| 5 | Fault-block carbonate platforms, CarboCAT (enhanced) | Masiero et al. 2020, *Comput. Geosci.* 138:104453, [10.1016/j.cageo.2020.104453](https://doi.org/10.1016/j.cageo.2020.104453) | [Liverpool repo](https://livrepository.liverpool.ac.uk/3079837/); [code](https://github.com/MindTheGap-ERC/CarboCATLite) | Conceptual extensional platforms | Prescribed fault subsidence map; production; transport; wave energy | Platform geometry vs conceptual models | **FT** | **DONE (case E)** |
| 6 | Central Luconia pinnacle, CarboKitten.jl | Hidding et al. 2026, *GMD* 19:6207, [10.5194/gmd-19-6207-2026](https://doi.org/10.5194/gmd-19-6207-2026) | [GMD](https://gmd.copernicus.org/articles/19/6207/2026/) | Miocene isolated platform, ~15.8–11.8 Ma | Three Bosscher–Schlager factories; subsidence 50 m/Myr; LR04-based sea level; time-step convergence tests | About 550 m modelled vs about 600 m carbonate in wells (qualitative vs seismic) | **FT** | Carbonate code check |
| 7 | Tulane Delta Basin TDB-12-1 (tank) | Straub lab, Zenodo 18992073 | [Zenodo](https://zenodo.org/records/18992073) (914.5 MB; 32 MB subsample at [19076639](https://zenodo.org/records/19076639)) | Laboratory fan-delta, 1285 h | Constant Qw and Qs; steady RSL rise | Hourly DEMs, which can be stacked into synthetic stratigraphy | DATA (grain mix and RSL rate unconfirmed) | Needs download permission |
| 8 | SAFL Delta Basin-2 (tank) | UMN Conservancy dataset | [UMN](https://conservancy.umn.edu/items/a4cdf6b2-0039-448e-a579-56b9e6f79add) | Laboratory delta | RSL 0.5 mm/h; Qw 5.0e-5 m³/s; Qs 5.0e-7 m³/s; subsidence 0.5–2 mm/h | Delta topography under varied subsidence (use the zero-tide runs) | DATA | Needs download permission |

The Congo fan (now case D) ranked first among new cases for three reasons. Its accommodation (flexure plus eustasy), its two-grain transport and its single point source match SedArch's core processes. Every coefficient is printed in the text. Its observations are integrated volumes, which a diffusion model can match even if it does not reproduce channel-scale detail.

The calibration is explicit. Slope-driven diffusion is 10⁻² km²/kyr in marine and 10⁻³ km²/kyr in continental settings for both grain sizes. Water-driven diffusion is 1.5 km²/kyr for sand and 10 km²/kyr for mud, and these values were tuned on fan length and width ([Archimer](https://archimer.ifremer.fr/doc/00646/75800/76723.pdf)). The authors also report what failed, which makes a fair comparison possible:

- Feeding the model with HydroTrend supply produced only one distally avulsing channel.
- Diffusion could not push flows onto the Northern Fan highs.

Validation should therefore target cycle volumes and fan extent, not avulsion positions, which depend on Dionisos's water-routing term ([Archimer](https://archimer.ifremer.fr/doc/00646/75800/76723.pdf)). The very large domain is a practical cost (1,383 × 468 km at 6 km gives about 230 × 78 cells). It is not an obstacle.

Ding et al. 2019 is a different kind of test. It is synthetic, uses a single lithology and is driven by stream power, so SedArch will not reproduce it layer for layer. It does provide a full, downloadable input deck with McKenzie subsidence parameters: lithosphere 125 km, ρm 3300, α 3.28e-5 K⁻¹, Ta 1333 °C, τ 62.8 Myr. It also defines diagnostics clearly: the shelf edge is set at a 0.025° critical slope, with five fixed cross-sections ([GMD](https://gmd.copernicus.org/articles/12/2571/2019/)). The paper is internally inconsistent on sea-level amplitude: the text says 50 m amplitude, the caption 50 m peak-to-peak. Settle this from the GitHub input before comparing.

The tank data fill the gap that no natural case can: boundary conditions known exactly. The SAFL Delta Basin-2 series is the only open set found where subsidence rate is the controlled variable ([UMN](https://conservancy.umn.edu/items/a4cdf6b2-0039-448e-a579-56b9e6f79add)).

### Tier 2: Strong targets once full texts or input tables are obtained

| Rank | Case and model | Citation / DOI | Open access | Setting, age, scale | Inputs known | Observations to match | Verified | Why good / poor |
|---|---|---|---|---|---|---|---|---|
| 9 | Gulf of Lions post-rift 20–0 Ma, Dionisos | Leroux et al. 2015, *BSGF* 186(4-5):291, [10.2113/gssgfbull.186.4-5.291](https://doi.org/10.2113/gssgfbull.186.4-5.291) | [HAL hal-01413034](https://hal.archives-ouvertes.fr/hal-01413034) (blocked) | Passive margin, 20–0 Ma, regional 3D | Seaward tilt subsidence about 0.16°/Ma; deep basin about 500 m/Ma (related Archimer text); Miocene tilt 0.12°/Myr ([HAL preprint](https://hal.sorbonne-universite.fr/hal-01136100v1/file/Leroux_2015_Sedimentary_markers.pdf)) | Paleomarkers on a 3D seismic grid, wells | ABS | Natural extension of case A. Tilt subsidence maps directly to a subsidence grid. Supply table not yet seen |
| 10 | Mururoa atoll, DIONISOS 2D | Montaggioni et al. 2015, *Sedimentology* 62:466, [10.1111/sed.12175](https://doi.org/10.1111/sed.12175) | [academia.edu preprint](https://www.academia.edu/13018382/Quaternary_atoll_development_new_insights_from_the_2_D_stratigraphic_forward_modelling_of_Mururoa_Island_Central_Pacific_Ocean) (blocked) | Atoll, 1.8 Ma–0, 2D strip | Subaerial weathering 250 m/Myr ([ESurf](https://esurf.copernicus.org/articles/11/917/2023/)); its production curves are reused as Dionisos defaults | Boreholes; three system transitions (toe-of-slope → open platform → framework reef) | ABS | Best 2D carbonate strip: simple setup, Quaternary sea level, one-to-one borehole match. Subsidence value not retrieved |
| 11 | Tahiti deglacial reefs, Dionisos 3D | Seard et al. 2013, *Sedimentology* 60:1357, [10.1111/sed.12030](https://doi.org/10.1111/sed.12030) | No (Wiley) | Volcanic-island reef, 23–6 ka | Coral-class parameters (reused by Boyden 2023) | IODP Exp. 310 cores | ABS | Strong: known deglacial sea level plus cores. Needs library copy |
| 12 | Great Bahama Bank leeward margin, DionisosFlow 2D | Busson et al. 2018, *Sed. Geol.* (PII S0037073818302495) | No | Platform to slope, 1.7–0 Ma | Three production and transport scenarios ([ScienceDirect](https://www.sciencedirect.com/science/article/abs/pii/S0037073818302495)) | ODP Leg 166 and BDP cores; present bathymetry; Western Line seismic | ABS (DOI not retrieved) | Best test of multi-grain carbonate transport down a slope |
| 13 | New Jersey margin, backstripping and forward models (non-Dionisos) | Steckler et al. 1993 (IAS SP 18) and 1999 (*Mar. Geol.*); data IODP Exp. 313, [10.2204/iodp.proc.313.2010](https://doi.org/10.2204/iodp.proc.313.2010) | Data open ([IODP-PANGAEA](https://iodp.pangaea.de/front_content.php?idcat=312)); papers partly ([Columbia](https://academiccommons.columbia.edu/doi/10.7916/D87S7ZW1)) | Passive margin, Oligocene–Miocene, 2D dip strip | Backstripped subsidence; sea level from Miller 2020 ([PANGAEA.923139](https://doi.pangaea.de/10.1594/PANGAEA.923139), CC-BY) | Clinoform rollovers at 60–130 m water depth; dated sequence boundaries | ABS / DATA | Classic 2D test of flexure plus sea level plus supply. Inputs must be rebuilt from several papers |
| 14 | Pannonian Messinian lake margin, Dionisos 3D | Csato et al. 2013, *Basin Res.* 25, [10.1111/j.1365-2117.2012.00553.x](https://doi.org/10.1111/j.1365-2117.2012.00553.x) | No | Lacustrine shelf–slope, late Miocene | Non-linear water-driven diffusion, multiple grain classes, flexure, compaction ([CSDMS](https://csdms.colorado.edu/wiki/Model:Dionisos)) | Messinian unconformity; subsequent normal regression | ABS | Tests flexure plus a dated base-level fall. Tables unverified |
| 15 | Holocene central Great Barrier Reef, Badlands | Salles et al. 2018, *PLOS ONE*, [10.1371/journal.pone.0195557](https://doi.org/10.1371/journal.pone.0195557); *Sci. Rep.* 8:5252 | [PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC5896951) | Mixed shelf, 14 ka–0, 500 m grid | Lambeck sea level; rainfall history; wave climate; reefs 5–25 m thick removed from the initial DEM | IODP 325 ages ([PANGAEA.763443](https://doi.pangaea.de/10.1594/PANGAEA.763443)); Holocene wedge up to 7.5 m | **FT** (PLOS) | Good 3D mixed case, but Badlands uses fuzzy-logic reef growth and stream power. Erodibility not given |
| 16 | Taiwan foreland, Dionisos | Nagel et al. 2018, *MPG*, [10.1016/j.marpetgeo.2018.05.034](https://doi.org/10.1016/j.marpetgeo.2018.05.034) | EarthArXiv [10.31223/osf.io/qpgdt](https://doi.org/10.31223/osf.io/qpgdt) | Foreland basin fed by a growing orogen | Not read | Not read | ABS | Potentially good flexure plus supply test with an open preprint |
| 17 | XES experimental basin (tank) | Paola et al. 2001, *GSA Today* 11(7) | Run figures only ([NAGT file 12182](https://www.nagt.org/details/files/12182.html)) | Tank with programmable subsiding floor | Spatially variable subsidence; two grain sizes; base-level curves | Sectioned stratigraphy | MEM / ABS | The only tank with a true subsidence map, but no DOI'd data archive was found ([CSDMS NCED](https://csdms.colorado.edu/wiki/Alldata:NCED_data_repository)) |

Montaggioni 2015 and Busson 2018 together form the natural carbonate pair after Madagascar:

- **Mururoa** tests production–depth curves, subsidence and subaerial erosion on a 2D strip.
- **The Great Bahama Bank** tests how carbonate sand and mud are exported down a slope, compared against ODP and BDP cores.

Both have Granjeon as co-author. Both draw on the shared Dionisos production library (Montaggioni, Kolodka, Lanteaume, Seard), which Boyden 2023 reproduces in its Fig. 2 ([ESurf](https://esurf.copernicus.org/articles/11/917/2023/)). With case C built, most production curves are already in hand. The missing numbers are subsidence, transport coefficients and supply.

### Tier 3: Useful partial or process-specific tests

| Rank | Case and model | Citation / DOI | Setting | Verified | Why moderate |
|---|---|---|---|---|---|
| 18 | Pannonian half-grabens, DionisosFlow fed by thermo-mechanical model | Balázs et al. 2019, *Földtani Közlöny* 149(3):183, [10.23928/foldt.kozl.2019.149.3.183](https://doi.org/10.23928/foldt.kozl.2019.149.3.183) ([open PDF](https://ojs.mtak.hu/index.php/foldtanikozlony/article/download/1698/1300)); Balázs et al. 2021, *GPC*, [10.1016/j.gloplacha.2020.103386](https://doi.org/10.1016/j.gloplacha.2020.103386) | Extensional basin | ABS | Imports modelled subsidence and half-graben geometries, so it is the closest Dionisos case to SedArch's fault module. Open PDF, contents unchecked |
| 19 | Sorbas Messinian mixed platform, DIONISOS 3D | Kolodka et al. 2016, *Basin Res.* 28:658, [10.1111/bre.12125](https://doi.org/10.1111/bre.12125) | Mixed carbonate–siliciclastic, Messinian | ABS | Good outcrop control: 4 sequences, 25 high-frequency sequences ([Bourillot 2010](https://www.researchgate.net/publication/229631723_Structure_and_evolution_of_a_Messinian_mixed_carbonate-siliciclastic_platform_The_role_of_evaporites_Sorbas_Basin_South-east_Spain)). Base level is interpretive |
| 20 | Northern Levant Miocene, Dionisos | Hawie et al. 2015, *Basin Res.*, [10.1111/bre.12156](https://doi.org/10.1111/bre.12156) ([HAL](https://hal.archives-ouvertes.fr/hal-01391556)) | Multi-source plus carbonate plus hemipelagic | ABS | Main result is qualitative: single-source scenarios fail ([EGU2015](https://meetingorganizer.copernicus.org/EGU2015/EGU2015-8909.pdf?pdf)) |
| 21 | Pearl River late-Quaternary clinothems, Dionisos (136 runs) | Qi et al. 2022, *Basin Res.*, [10.1111/bre.12738](https://doi.org/10.1111/bre.12738) | Shelf margin, late Quaternary | ABS | Good shelf-edge trajectory and MTD-volume test if the inputs are tabulated ([summary](https://www.cup.edu.cn/geosci/docs/2022-12/1f88bf68addf48c49db2632cf95b5e80.pdf)) |
| 22 | Trinidad Pleistocene slope fan, DionisosFlow | Hawie et al. 2018, *MPG* | Slope fan | ABS | Thickness trend and compensational stacking between published horizons ([ScienceDirect](https://www.sciencedirect.com/science/article/abs/pii/S0264817217305147)) |
| 23 | Adriatic post-LGM, SedFlux + HydroTrend | Syvitski et al. 2006; Maselli et al. | Shelf transgression, 21 ka–0 | ABS | Well-known sea level and supply; the final run matched modern bathymetry only after the sea-level curve was modified ([S&D](https://searchanddiscovery.com/documents/2006/06073syvitski/index.htm)) |
| 24 | Niger Delta intraslope basins, Dionisos | Chima et al. 2020, *GPC*, [10.1016/j.gloplacha.2020.103355](https://doi.org/10.1016/j.gloplacha.2020.103355) | Gravity-tectonic margin, Plio-Pleistocene | ABS | Needs shale-tectonic subsidence maps; observations in Chima 2019 *MPG* |
| 25 | Levant shelf / Nile, DionisosFlow | Zucker et al. 2021, *MPG*, [10.1016/j.marpetgeo.2020.104876](https://doi.org/10.1016/j.marpetgeo.2020.104876) | Along-margin transport | ABS | Tests a process SedArch may lack: margin-parallel currents ([HUJI](https://cris.huji.ac.il/en/publications/the-accretion-of-the-levant-continental-shelf-alongside-the-nile/)) |
| 26 | Aruba reef terraces, DionisosFlow | Preprint, ESSOAr | Quaternary terraces | ABS | ±0.5 m model uncertainty; wave and basement-slope control ([ESSOAr](https://essopenarchive.org/doi/full/10.22541/essoar.174060566.60651312/v2)) |
| 27 | Rhine-Meuse Holocene delta (data) | HOLSEA-NL, *ESSD* 17:545 (2025) | Coastal plain, Holocene | DATA | 712 water-level indicators ([ESSD](https://essd.copernicus.org/articles/17/545/2025/)); tests fluvial aggradation more than marine dispersal |
| 28 | Fraser River Delta, DionisosFlow | Ayranci 2022, *Appl. Sci.* 12:2399, [10.3390/app12052399](https://doi.org/10.3390/app12052399) | Modern delta | ABS | Open access (MDPI); contents unchecked |
| 29 | Volve field, GPM | Otoo & Hodgetts 2021, *GMD* 14:2075, [10.5194/gmd-14-2075-2021](https://doi.org/10.5194/gmd-14-2075-2021) | Jurassic shallow marine, 24 wells | ABS | Open well data, but the GPM input deck is not public ([GMD](https://gmd.copernicus.org/articles/14/2075/2021/)) |
| 30 | Volga/Caspian, DELTASIM | Hoogendoorn et al. 2008, *Comput. Geosci.* 34:1394, [10.1016/j.cageo.2008.02.006](https://doi.org/10.1016/j.cageo.2008.02.006) | River-dominated delta under fast base-level change | ABS | Strong forcing; paywalled, no input files ([dissem.in](https://dissem.in/p/36358935/process-response-modelling-of-fluvio-deltaic-stratigraphy)) |

### Tier 4: Poor validation targets or code-verification only

These are listed so they are not chased by mistake.

Dionisos carbonate industry studies publish grid and time step at best, never production tables or diffusion coefficients. They include:
- Abu Dhabi Lower Cretaceous: 14 textures, 200 m cells, 50 kyr step ([OnePetro](https://onepetro.org/SPEADIP/proceedings-abstract/15ADIP/15ADIP/D041S077R005/179850))
- Sarvak (Persian Gulf)
- Central Luconia
- Brazil pre-salt
- the Oman Shu'aiba and Natih platforms

Synthetic Dionisos papers have no field data and are useful only as code-to-code benchmarks ([Crossref list](https://api.crossref.org/works?query.bibliographic=Dionisos+stratigraphic+model+Granjeon&rows=60&select=DOI,title,author,container-title,issued)):
- Burgess et al. 2008
- Sømme et al. 2009
- Zhang et al. 2018
- Csato et al. 2014
- Harris et al. 2017

Alzaga-Ruiz et al. 2009 (Gulf of Mexico) couples gravitational collapse to sedimentation and is hard to rebuild.

Other models with unpublished inputs:
- GPM's CSDMS entry states that no calibration data sets are available ([CSDMS](https://csdms.colorado.edu/wiki/Model:GPM)).
- Global goSPL runs are far beyond basin scale, although its regional examples are open code tests ([CSDMS goSPL](https://csdms.colorado.edu/wiki/Model:Gospl)).
- The Eel River 1997 flood budget is an excellent observed mass balance: about 6.7 × 10⁹ kg deposited on the mid-shelf out of 34–45 × 10⁹ kg delivered. It works at event scale and is controlled by fluid mud, so it is only a sanity check for a diffusion model ([W&M](https://scholarworks.wm.edu/vimsarticles/278)).

Three items are worth keeping apart as **analytic verification**, not validation, because they test the numerics before any natural case:
- Kenyon & Turcotte (1985) delta similarity solution
- Rivenæs (1992) two-lithology diffusion
- the STRATA freeware tutorial runs ([manual](https://www.jsg.utexas.edu/flemings/files/Strata_Manual1.pdf); [tutorial](https://www.jsg.utexas.edu/flemings/files/Strata_tutorial.pdf))

The Rivenæs papers are paywalled and their coefficients were not recorded.

## Each SedArch process has at least one clean test

Mapping the cases onto SedArch's modules shows how far the tiers already reach:

| SedArch process | Best open test | Best natural test (needs full text) |
|---|---|---|
| Multi-grain diffusion | Congo fan (sand/mud coefficients printed); SAFL/TDB tanks; Rivenæs analytic | Great Bahama Bank slope; Pearl River |
| Carbonate production vs depth | Madagascar (C); CarboKitten Bosscher–Schlager | Mururoa; Tahiti |
| Subsidence maps | Ding 2019 (McKenzie β field); SAFL DB-2 | Gulf of Lions 20–0 Ma tilt; New Jersey backstrip |
| Flexure | Congo fan (flexure-only accommodation); pyBadlands flexure example | Pannonian; Taiwan foreland |
| Sea-level curves | Spratt & Lisiecki (0–800 ka, about 9–12 m 1σ; [NOAA](https://www.ncei.noaa.gov/pub/data/metadata/published/paleo/json/noaa-ocean-19982.json)); LR04 ([NOAA DOI](https://doi.org/10.25921/K88J-0106)); Miller 2020 (0–66 Ma, CC-BY; [PANGAEA](https://doi.pangaea.de/10.1594/PANGAEA.923139)) | all |
| Faults and folds | Masiero 2020 fault blocks (E); trishear growth folds (F); Zagros (G); Sobrarbe (H); Tremp (I); Clevis foreland (J); Dead Sea bends (K) | Balázs 2019 half-grabens |

Faults were the weakest area at the time of the search; cases E-K, built since, now test the fault, fold, thrust and strike-slip processes against published models. No Dionisos paper found treats faults as an explicit, tabulated input. The best options are the a-priori fault subsidence fields in enhanced CarboCAT ([CSDMS](https://csdms.colorado.edu/wiki/Model:CarboCAT)) and the imported half-graben subsidence in Balázs et al. ([open PDF](https://ojs.mtak.hu/index.php/foldtanikozlony/article/download/1698/1300)).

No true multi-code stratigraphic inter-comparison exists. The XES basin was designed for that purpose, but its data trail is legacy NCED files ([SERC](https://serc.carleton.edu/NAGTWorkshops/sedimentary/models/how_xes_basin_works.html)). Any SedArch-vs-Dionisos, -Badlands or -CarboCAT comparison would therefore itself be new.

## Recommended order for the next cases

Cases A-K in the status table are built. The order below continues from
the review's remaining tier-1 and tier-2 items; its numbers are an order,
not case letters (a case takes the next free letter when it is built).

1. **Ding et al. 2019 synthetic margin.** A model-to-model test of subsidence plus sea level on shoreline and shelf-edge trajectories, run from the GitHub deck ([GMD](https://gmd.copernicus.org/articles/12/2571/2019/)).
2. **Leroux et al. 2015 Gulf of Lions 20–0 Ma.** Extends case A to the post-rift tilt (subsidence-map test). It needs the HAL PDF, fetched by you because HAL blocks automated access ([HAL](https://hal.archives-ouvertes.fr/hal-01413034)).
3. **Montaggioni et al. 2015 Mururoa (2D).** The first observationally constrained carbonate strip. It needs the Wiley full text.
4. **Balázs et al. 2019 Pannonian half-grabens.** Tests the fault module against imported half-graben subsidence (open PDF), after the conceptual fault-block test of case E.
5. **SAFL Delta Basin-2 or TDB-12-1 tank.** A known-boundary-condition test of two-grain diffusion under controlled subsidence. Needs your permission to download (32 MB TDB subsample first).
6. **CarboKitten Central Luconia pinnacle.** A carbonate code check of Bosscher–Schlager factories against a published run.

The longer-term targets are the Great Bahama Bank, Tahiti and New Jersey.

Following the project rule of validating with `examples/`, each new case should become a new example with its reference output.

## Gaps: what must be obtained before rebuilding

Paywalled or blocked full texts whose input tables are still missing:

| Paper | Inputs missing |
|---|---|
| Leroux 2015 *BSGF* | Supply by grain size |
| Montaggioni 2015 *Sedimentology* | Subsidence rate; diffusion coefficients |
| Seard 2013 *Sedimentology* | Grid, step, production table |
| Busson 2018 *Sed. Geol.* | Volume and DOI; production and transport scenarios |
| Kolodka 2016 *Basin Res.* | Production curves; supply |
| Csato 2013 *Basin Res.* | Grid, coefficients, supply |
| Hawie 2015 *Basin Res.* | Source-split supply |
| Zucker 2021 *MPG* | All setup |
| Nagel 2018 *MPG* | All setup; the preprint may suffice |
| Chima 2020 *GPC* | All setup |
| Qi 2022 *Basin Res.* | Run parameters |
| Steckler 1993/1999; Rivenæs 1992/1997; Kenyon & Turcotte 1985; Jordan & Flemings 1991 | Diffusivities, rigidity, time steps |

Supplements and tables not read even where the paper is open:
- Boyden 2023, Tables 1 and 3 (diffusion coefficients)
- the Ding 2019 supplement (erodibility, diffusion)
- Balázs 2019 (open, unread)
- the Lanteaume 2018 HAL PDF (source of the tabular-coral curve)

Theses likely to hold the richest Dionisos input tables are Leroux's 2012 Brest PhD and Hawie's 2014 IFPEN PhD. Neither was opened.

Unverified identities:
- authors of the Oman Shu'aiba *MPG* 2018 paper
- the Aruba preprint's authors and journal
- whether Granjeon co-authored Qi 2022, Lasabuda 2024 or the Shelburne 2021 study
- data DOIs for XES 99/02/06, Tahiti IODP 310, Po/PASTA and the New Jersey MCS seismic

The Rabineau 2005 and Leroux 2014 papers themselves were not re-read in these notes. Their ranking rests on project status and the PROMESS1 data.

## Conclusion

The literature splits cleanly. Dionisos studies are scientifically rich but rarely rebuildable from open text, and Laurent 2020 is the one exception confirmed so far. Open-code models (pyBadlands, CarboCAT, CarboKitten) and tank archives are rebuildable but say less about natural systems. The most efficient programme alternates between the two: each Dionisos natural case is paired with an open-input check of the same process. Examples are Congo with Ding for clastic transport and subsidence, Mururoa with CarboKitten for carbonate production, and Gulf of Lions 20–0 Ma with CarboCATLite or Balázs for subsidence maps and faults. That way a misfit can be traced to either the physics or the inputs.

Two strategic points follow. First, the bottleneck is library access, not data. About a dozen paywalled papers hold the coefficients, and obtaining them is a bigger lever than searching for more cases. Second, Brest/Ifremer authors usually deposit author PDFs on Archimer or HAL ([Archimer](https://archimer.ifremer.fr/doc/00646/75800/76723.pdf)). Following that group's output (Rabineau, Leroux, Laurent, Chima) is the most reliable route to further open, fully numeric Dionisos setups that build on the Gulf of Lions work already done.
