# Depositional-system examples

Seventy-seven runs, each a classic depositional setting, from alluvial fans to atolls,
rift lakes, sinking margins, eroding uplands and sea-level cycles. Each one names its nearest real-world analog and
says what to look for in the result, so you can check the model against geology
you know.

All examples use the same grid and time span:

| | |
|---|---|
| Grid | 160 × 100 nodes, 100 m cells (16 km west–east × 10 km south–north); example 3: 280 × 180 nodes, 500 m cells (140 × 90 km); example 6: 1 km cells (160 × 100 km); example 14: 400 × 160 nodes, 25 m cells (10 × 4 km); example 15: 171 × 371 nodes, 100 m cells (17 × 37 km); examples 62, 64 and 65: 10 m cells (62 and 65: 250 × 20 nodes; 64: 140 × 20); example 63: 120 × 31 nodes, 25 m cells; example 66: 500 × 10 nodes, 5 m cells; example 67: 100 × 40 nodes, 1 km cells (100 × 40 km); examples 68-75: 40 × 30 nodes, 1 km cells (40 × 30 km); example 76: 100 × 60 nodes, 10 m cells (1 km × 600 m); example 77: 80 × 50 nodes, 1 km cells (80 × 50 km) |
| Time | 50 steps of 2 ka (100 ka); example 3: 100 steps of 50 years; example 6: 50 steps of 10 years; example 14: 40 steps of 1 ka; example 15: 200 steps of 0.5 ka; examples 27, 45 and 46: 40 steps of 5 ka (200 ka); examples 34–36: 50 steps of 10 ka (500 ka); example 37: 60 steps of 10 ka (600 ka); example 38: 100 steps of 2.5 ka (250 ka); examples 39, 41 and 49: 100 steps of 2 ka (200 ka); examples 43, 44 and 47: 50 steps of 10 ka (500 ka); example 57: 12 steps of 5 ka (60 ka); example 58: 30 steps of 2 ka (60 ka); example 59: 40 steps of 2.5 ka (100 ka); example 60: 55 steps of 2 ka (110 ka); example 61: 50 steps of 2 ka (100 ka); examples 62, 65 and 66: 3 steps of 1 ka; example 63: 2 steps of 1 ka; example 64: 20 steps of 2 ka (40 ka); example 67: 50 steps of 4 ka (200 ka); examples 68-75: 500 steps of 10 ka (5 Ma); example 76: 300 steps of 10 ka (3 Ma); example 77: 100 steps of 10 ka (1 Ma) |
| Orientation | x west → east, y south → north; land in the west unless stated |
| Sediments | gravel 2 mm, sand 0.25 mm, mud 0.02 mm, plus carbonate (1 mm) grown in place |

## The examples

| Folder | Setting | Processes | Nearest analog |
|---|---|---|---|
| [01_scree_apron](01_scree_apron/NOTE.md) | **Scree apron**: coalescing alluvial fans at a range front | Dispersion · Channels | three fans south of Badwater, Black Mountains front, Death Valley, California (Jayko 2005) |
| [02_braided_gravel_sheet](02_braided_gravel_sheet/NOTE.md) | **Braided gravel sheet**: a high-load river on a steep plain | Dispersion · Channels | Waimakariri River, Canterbury Plains, New Zealand (Hudson 2005; Hicks et al. 2002) |
| [03_sinuous_floodbelt](03_sinuous_floodbelt/NOTE.md) | **Sinuous floodbelt**: a great river with bends on a sinking plain, at its real size | Channels (bends, belts, flood mud) · Tectonics | Mississippi floodplain near Ferriday, Louisiana, last 5,000 years (Aslan and Autin 1999; Saucier 1994) |
| [04_birdsfoot_lobes](04_birdsfoot_lobes/NOTE.md) | **Bird's-foot lobes**: river-dominated delta into calm water | Dispersion · Channels | Wax Lake Delta, Louisiana, 1973-2016 (Shaw 2013; Shaw et al. 2018) |
| [05_cuspate_wavefront](05_cuspate_wavefront/NOTE.md) | **Cuspate wavefront**: wave-dominated delta | Dispersion · Channels · Waves | Sao Francisco delta, Brazil |
| [06_tidal_funnel](06_tidal_funnel/NOTE.md) | **Tidal funnel**: a tide-dominated delta at its real size | Channels · Tides · Provenance | Fly River delta, Gulf of Papua (Harris et al. 1993, 2004; Wolanski et al. 1995; Canestrelli et al. 2010) |
| [07_strandplain_drift](07_strandplain_drift/NOTE.md) | **Strandplain drift**: wave-built shoreface fed by longshore drift | Dispersion · Channels · Waves | Nayarit strandplain, Pacific coast of Mexico |
| [08_ooid_ramp](08_ooid_ramp/NOTE.md) | **Ooid ramp**: carbonate ramp without a rim | Waves · Growth · Sea level | Ooid sands near Sila, western Sabkha Matti, Abu Dhabi (Persian Gulf) |
| [09_windward_rim](09_windward_rim/NOTE.md) | **Windward rim**: barrier reef in front of a lagoon | Waves · Growth · Sea-level curve | Belize barrier reef at Carrie Bow Cay (Shinn et al. 1982; Gischler and Hudson 2004) |
| [10_lagoon_ring](10_lagoon_ring/NOTE.md) | **Lagoon ring**: atoll on a subsiding volcanic cone | Dispersion · Waves · Growth · Tectonics · Sea-level curve | Enewetak / Bikini atolls, Marshall Islands |
| [11_reef_versus_river](11_reef_versus_river/NOTE.md) | **Reef versus river**: mixed carbonate-siliciclastic shelf | Dispersion · Channels · Waves · Growth | Central Great Barrier Reef shelf (Burdekin River), Australia |
| [12_pinnacle_field](12_pinnacle_field/NOTE.md) | **Pinnacle field**: isolated reefs on a drowning ramp | Dispersion · Growth · Sea-level curve | Silurian pinnacle reefs of the Michigan Basin; modern pinnacles of the South China Sea |
| [13_basin_floor_lobes](13_basin_floor_lobes/NOTE.md) | **Basin-floor lobes**: turbidity currents on the sea floor of a small sand-rich fan | Channels | Navy Fan, California Borderland (Normark et al. 1979; Piper and Normark 1983; Bowen et al. 1984; Normark and Piper 1984) |
| [14_gullied_slope](14_gullied_slope/NOTE.md) | **Gullied slope**: gullies, put in at the start, keep their shape while mud buries them | Channels · Pelagic rain | Continental slope off northern California, north of the Eel River (Spinelli and Field 2001; Field et al. 1999) |
| [15_halfgraben_lake](15_halfgraben_lake/NOTE.md) | **Half-graben lake**: a lake that sinks along one fault, the last 100,000 years | Channels · Pelagic rain · Faults · Bedrock units · Provenance · Lake-level curve | Bear Lake, Utah and Idaho (Colman 2006; McCalpin 2003) |
| [16_thrustfront_wedge](16_thrustfront_wedge/NOTE.md) | **Thrust-front wedge**: foreland basin in front of a thrust | Dispersion · Channels · Tectonics · Faults | South-Pyrenean foreland (Tremp-Graus basin), Spain |
| [17_releasing_bend_trough](17_releasing_bend_trough/NOTE.md) | **Releasing-bend trough**: a lake on a strike-slip fault that bends, over 3 km of slip; its layers are carried away from the trough | Pelagic mud · Faults with lateral motion | Lake Hazar, East Anatolian Fault, Turkey |
| [18_falling_stage_wedge](18_falling_stage_wedge/NOTE.md) | **Falling-stage wedge**: forced regression | Dispersion · Channels · Waves · Sea-level curve | Late Pleistocene forced-regressive wedges, Rhone shelf (Gulf of Lions) |
| [19_drowning_shoreline](19_drowning_shoreline/NOTE.md) | **Drowning shoreline**: transgression | Dispersion · Channels · Waves · Sea-level curve | Holocene transgression of the US mid-Atlantic shelf |
| [20_cyclothem_stack](20_cyclothem_stack/NOTE.md) | **Cyclothem stack**: highstand and lowstand cycles | Dispersion · Channels · Waves · Sea-level curve | Late Pleistocene shelf-margin deltas of the Gulf of Mexico (Lagniappe delta) |
| [21_incised_valley_fill](21_incised_valley_fill/NOTE.md) | **Incised valley fill**: the Gironde valley since the lowstand, at its real size | Channels · Tides · Sea-level curve · Provenance | Gironde estuary, France (Allen and Posamentier 1993; Lericolais et al. 2001) |
| [22_longshore_spit](22_longshore_spit/NOTE.md) | **Longshore spit**: drift-built spit at a coastal corner | Dispersion · Channels · Waves · Wave currents | Sandy Hook spit, New Jersey |
| [23_sheetflood_fan_delta](23_sheetflood_fan_delta/NOTE.md) | **Sheetflood fan delta**: unconfined floods building a fan into the sea | Dispersion · Sheet flow | Dahab and Nuweiba fan deltas, Gulf of Aqaba |
| [24_reef_gap_fans](24_reef_gap_fans/NOTE.md) | **Reef gap fans**: fringing reef cut by fan deltas | Dispersion · Sheet flow · Growth (water clarity) | Fringing reefs of the Gulf of Aqaba between Eilat and Nuweiba, with gaps at the wadi fan deltas |
| [25_compacting_mud_delta](25_compacting_mud_delta/NOTE.md) | **Compacting mud delta**: a muddy delta sinking under its own weight | Dispersion · Channels · Tectonics · Compaction | Mississippi River delta plain, Louisiana |
| [26_relay_ramp_rift](26_relay_ramp_rift/NOTE.md) | **Relay ramp rift**: two overlapping normal faults that link | Dispersion · Channels · Faults (linkage, structure first, sub-steps) | relay ramps of the Gulf of Suez and Gulf of Corinth rifts |
| [27_flexural_sag_delta](27_flexural_sag_delta/NOTE.md) | **Flexural sag delta**: a shelf-edge delta loading a cooling rift margin | Dispersion · Channels · Flexure · Thermal subsidence | post-rift deltas of the Nile and Niger margins |
| [28_offset_fan_belt](28_offset_fan_belt/NOTE.md) | **Offset fan belt**: river fans carried along a strike-slip fault | Dispersion · Channels · Faults (lateral motion) | offset fans of the Dead Sea Transform and the San Andreas fault |
| [29_listric_rollover_delta](29_listric_rollover_delta/NOTE.md) | **Listric rollover delta**: growth fault with inclined shear | Dispersion · Channels · Faults (inclined-shear profile) | growth faults of the Niger Delta and the Texas Gulf Coast |
| [30_blind_thrust_fold](30_blind_thrust_fold/NOTE.md) | **Blind thrust fold**: fault-propagation fold with growth strata | Dispersion · Channels · Faults (trishear profile, tip propagation) | Wheeler Ridge, California; Sant Llorenc de Morunys, south Pyrenees |
| [31_footwall_uplift_gulf](31_footwall_uplift_gulf/NOTE.md) | **Footwall uplift gulf**: elastic dislocation on a rift margin | Dispersion · Channels · Faults (elastic profile) | southern margin of the Gulf of Corinth |
| [32_fault_bend_piggyback](32_fault_bend_piggyback/NOTE.md) | **Fault-bend piggy-back basin**: a thrust sheet over a ramp | Dispersion · Channels · Faults (fault-bend profile, lateral motion) | Ager and Tremp basins on the Montsec sheet, south Pyrenees; Pine Mountain thrust sheet, Appalachians |
| [33_detachment_fold_growth](33_detachment_fold_growth/NOTE.md) | **Detachment fold growth strata**: a fold rising in a delta front | Dispersion · Channels · Faults (detachment-fold profile) | Niger Delta toe; Zagros (Dezful embayment) |
| [34_thrust_range_foreland](34_thrust_range_foreland/NOTE.md) | **Thrust range and foreland**: a rising range cut by rivers | Dispersion · Stream power · Faults (fault-bend profile) | Siwalik front of the Himalaya; foothills of western Taiwan |
| [35_thrust_load_foredeep](35_thrust_load_foredeep/NOTE.md) | **Thrust-load foredeep**: a flexural foreland basin | Dispersion · Stream power · Faults (fault-bend profile) · Flexure (thrust load) | Ebro basin, Swiss Molasse, Ganges foredeep (at a small scale) |
| [36_orographic_range_rain](36_orographic_range_rain/NOTE.md) | **Orographic range rain**: a range eroded faster on its windward side | Dispersion · Stream power (orographic rain) · Hillslope diffusion · Faults · Erosion maps | Olympic Mountains, Washington; Southern Alps, New Zealand |
| [37_critical_taper_wedge](37_critical_taper_wedge/NOTE.md) | **Critical-taper wedge**: thrusts that break forward and slip out of sequence | Dispersion · Stream power · Hillslope diffusion · Faults (fault-bend profile, thrust sequence by taper) · Erosion maps | Taiwan foothills; sub-Andean belt of Bolivia |
| [38_trishear_folded_layers](38_trishear_folded_layers/NOTE.md) | **Trishear folded layers**: a blind thrust folds a carbonate platform | Dispersion · Growth · Sea-level curve · Faults (trishear profile, folding of buried layers) | Sant Llorenc de Morunys, south Pyrenees; folded platforms of the Zagros |
| [39_thrust_stack_repeat](39_thrust_stack_repeat/NOTE.md) | **Thrust stack**: imbricates carry their hanging wall over the basin fill | Dispersion · Channels · Faults (fault-bend profile, lateral motion, thrust sequence by slip, thrust stacking) | foothills of the Canadian Rockies; Moine thrust belt |
| [40_fan_delta_collapse](40_fan_delta_collapse/NOTE.md) | **Fan-delta collapse**: slumps, debris lobes and turbidites; one earthquake in each step of 50 years | Dispersion · Rivers · Slope failure (debris flows, turbidity currents) | the Meganitis fan delta, Gulf of Corinth, Greece |
| [41_karst_cycle_platform](41_karst_cycle_platform/NOTE.md) | **Karst cycle platform**: exposure surfaces on a carbonate platform | Dispersion · Growth · Karst (exposure, dissolution) | Pleistocene of the Bahamas and Florida Keys |
| [42_macrotidal_estuary](42_macrotidal_estuary/NOTE.md) | **Macrotidal estuary**: tidal channels, sand bars and mud flats | Dispersion · Channels · Tides (prism currents, erosion, settling) | Severn estuary and Bristol Channel, UK; Cobequid Bay – Salmon River, Bay of Fundy |
| [43_pelagic_drape_ccd](43_pelagic_drape_ccd/NOTE.md) | **Pelagic drape and CCD**: hemipelagic mud, carbonate ooze and a condensed basin floor | Dispersion · Pelagic rain (hemipelagic, ooze, CCD) | northern Gulf of Mexico slope; Ontong Java Plateau flanks |
| [44_silled_basin_source_rock](44_silled_basin_source_rock/NOTE.md) | **Silled basin source rock**: organic-rich mud under stagnant water | Dispersion · Pelagic rain · Organic matter (TOC, stagnant anoxic water) | Cariaco Basin, Venezuela; Black Sea; Kimmeridge Clay, North Sea |
| [45_salt_withdrawal_minibasins](45_salt_withdrawal_minibasins/NOTE.md) | **Salt withdrawal minibasins**: a delta sinking into salt, diapirs and rim synclines | Dispersion · Channels · Salt (viscous flow, withdrawal, diapirs) | northern Gulf of Mexico salt basin; Lower Congo Basin, Angola |
| [46_backstripped_shelf_margin](46_backstripped_shelf_margin/NOTE.md) | **Backstripped shelf margin**: a compacting muddy delta on a sinking margin, backstripped after the run to recover its tectonic subsidence | Dispersion · Channels · Tectonics · Flexure (Airy) · Compaction · Backstripping | backstripping of passive-margin wells, US Atlantic margin (COST B-2) and North Sea |
| [47_cuesta_scarp_retreat](47_cuesta_scarp_retreat/NOTE.md) | **Cuesta scarp retreat**: rivers cutting a rising upland of dipping sandstones and shales | Dispersion · Tectonics · Stream power · Bedrock units (erodibility, what each sheds) | Book Cliffs and Grand Staircase, Colorado Plateau (Utah); Cotswold and Chiltern escarpments, England |
| [48_carbonate_factory_ramp](48_carbonate_factory_ramp/NOTE.md) | **Carbonate factory ramp**: tropical shoal, cool-water ramp and mud mounds sorted by depth | Dispersion · Growth (factory presets: tropical, cool-water, mud mound; growth map) | Mississippian ramps of Ireland, Belgium and New Mexico (Waulsortian mud mounds) |
| [49_cemented_platform_top](49_cemented_platform_top/NOTE.md) | **Cemented platform top**: hardgrounds and meteoric cement under sea-level cycles | Dispersion · Waves · Growth · Sea-level curve · Cementation (marine, meteoric) | Pleistocene of the Bahamas and Florida; hardgrounds of the Persian Gulf |
| [50_delta_supply_ensemble](50_delta_supply_ensemble/NOTE.md) | **Delta supply ensemble**: 40 runs of a shelf delta, which value moves the shoreline | Dispersion · Channels · Tectonics · Ensemble (Morris method; measures) | supply versus accommodation in shelf deltas (Holocene Rhône and Ebro) |
| [51_delta_calibration](51_delta_calibration/NOTE.md) | **Delta calibration**: sand supply, subsidence and sea level of the same delta found again from its sand fraction, shoreline, isopach and top surface (a twin experiment) | Dispersion · Channels · Tectonics · Calibration (Nelder–Mead; misfit maps) | calibration of forward models to wells and seismic horizons |
| [52_synthetic_seismic_margin](52_synthetic_seismic_margin/NOTE.md) | **Synthetic seismic margin**: a shelf-margin delta through two sea-level cycles, seen as a high-resolution seismic dip line and strike line (SEG-Y) and three wells (LAS) | Dispersion · Channels · Waves · Tectonics · Compaction · Synthetic seismic and wells | high-resolution seismic of the Late Quaternary shelf-margin wedges of the Gulf of Lions |
| [53_rift_provenance_fans](53_rift_provenance_fans/NOTE.md) | **Rift provenance fans**: a marine half-graben fed by footwall fans, an axial river and a dip-slope stream, the sediment of each (and the eroded bedrock) tracked as a named source; two wells log the sources with depth | Dispersion · Channels · Faults · Compaction · Provenance · Synthetic wells | footwall fan deltas and axial deltas of the Gulf of Corinth and Gulf of Suez rifts |
| [54_shoreface_facies_cycles](54_shoreface_facies_cycles/NOTE.md) | **Shoreface facies cycles**: a wave-influenced delta and shelf wedge through two sea-level cycles, its deposit classed by `[[facies]]` rules into fluvial channel, floodplain, shoreface, offshore transition, shelf sand and offshore mud; net-to-gross, connected sand bodies and three wells logging the facies | Dispersion · Channels · Waves · Tectonics · Compaction · Facies · Synthetic wells | regressive–transgressive shoreface cycles of the Book Cliffs (Utah) and the Late Quaternary Rhône shelf |
| [55_gulf_rift_checkpoints](55_gulf_rift_checkpoints/NOTE.md) | **Gulf rift checkpoints**: two normal faults that link half way through the run, a river through the relay ramp, waves, compaction, flexure, facies and a well; `[checkpoint]` writes the full state every 15 steps and `python -m sedarch --restart` continues the run from any of them to the same bytes | Dispersion · Channels · Waves · Faults · Flexure · Compaction · Facies · Synthetic wells · Checkpoints | linked border faults and fan deltas of the Gulf of Corinth rift (Greece) |
| [56_ria_stability_control](56_ria_stability_control/NOTE.md) | **Ria stability control**: a drowned river valley with steep walls fills with river sand and mud, slope dispersion, soil creep and a 6 m tide whose mud is slow to settle; `[stability] diffusion_number = 0.2` keeps the dispersion stable and `cap_factor = 15` lets the tide spread its load to the end; the log ends with the stability table | Dispersion · Channels · Hillslope · Tides · Stability | the rias of Galicia (NW Spain) and the drowned valleys of south-west England (Fal, Dart) |
| [57_deltaic_reservoir_export](57_deltaic_reservoir_export/NOTE.md) | **Deltaic reservoir export**: two rivers build a wave-influenced delta through a 12 m fall and rise of sea level, with compaction, facies and provenance; after the run the final layers go to an Eclipse corner-point grid (`model.grdecl`: ACTNUM, PORO, grain fractions, facies, NTG, sources), the horizons to ZMAP+ and CPS-3 grids and points, the layers to a table | Dispersion · Channels · Waves · Compaction · Facies · Provenance · Export | the Late Pleistocene Rhone and Ebro shelf wedges, built into reservoir grids |
| [58_shelf_sediment_budget](58_shelf_sediment_budget/NOTE.md) | **Shelf sediment budget**: a river and waves build a shelf through a 15 m fall and rise of sea level on a subsiding margin, with compaction; `[budget]` writes, per step, the volume of each grain class that every process added or took away (`budget.csv`), and the log ends with the run totals | Dispersion · Channels · Waves · Compaction · Tectonics · Budget | late Quaternary shelf budgets through a sea-level cycle (Gulf of Lions, Adriatic) |
| [59_imported_fault_interpretation](59_imported_fault_interpretation/NOTE.md) | **Imported fault interpretation**: a half-graben on a grid placed in UTM coordinates and turned 20°; its three normal faults come from interpretation exports (a Petrel-style CSV of traces, X Y Z fault sticks with 999 separators) and the base of the soft pre-rift cover from a depth horizon of scattered points; stream power strips the footwall cover, an axial river fills the basin | Dispersion · Channels · Stream power · Bedrock units · Faults · Import | half-graben basins built from seismic interpretation (Viking Graben, Gulf of Corinth) |
| [60_shelf_systems_tracts](60_shelf_systems_tracts/NOTE.md) | **Shelf systems tracts**: a mud-rich river builds a delta into a shallow bay through a stillstand, a 2 m fall, a lowstand, a rise and a second stillstand; `[sequence]` measures the shoreline in every step, names the systems tract (HST, FSST, LST, TST, HST) and the key surfaces (BSFR, SB, MRS, MFS), and maps the accommodation, A/S and the tract of every layer | Dispersion · Channels · Tectonics · Sequence | shoreline trajectories and systems tracts of late Quaternary shelf deltas (Rhone, Po) |
| [61_upland_river_margin](61_upland_river_margin/NOTE.md) | **Upland river margin**: an uplifting upland drains across a coastal plain to a shelf; `[landformDynamics]` routes the rivers on the surface, cuts valleys by stream power, fills the plain, spreads the load down the sea floor and lets creep smooth land and sea floor | Landform dynamics · Tectonics · Budget | small mountainous rivers on narrow shelves; source-to-sink landscape-evolution models |
| [62_tsunami_sand_sheet](62_tsunami_sand_sheet/NOTE.md) | **Tsunami sand sheet**: three tsunamis take sand from the shoreface and lay sheets that thin landward and end about half way to the run-up limit; `inverse.toml` works back from boulders and sheets to flow speeds | High-energy events | 2004 Indian Ocean tsunami at Ranganathapuram, Tamil Nadu |
| [63_outburst_flood_fan](63_outburst_flood_fan/NOTE.md) | **Outburst flood fan**: a glacial lake outburst flood runs down a valley at 9 m/s, 9 m deep, and builds a fan delta in a lake | High-energy events · Sheet flow | 2023 South Lhonak outburst flood, Sikkim |
| [64_storm_washover_reworking](64_storm_washover_reworking/NOTE.md) | **Storm washover reworking**: storm surges every 2 ka lay washover sheets while the sea rises; the later surges rework the drowned older sheets | High-energy events · Sea level | washover sheets of transgressive barrier coasts |
| [65_tsunami_sensitivity_ensemble](65_tsunami_sensitivity_ensemble/NOTE.md) | **Tsunami sensitivity ensemble**: a Morris ensemble of example 62 over the Froude number, flow depth, run-up and source | High-energy events · Ensembles | sensitivity studies of tsunami sediment models |
| [66_kalpakkam_tsunami_sheet](66_kalpakkam_tsunami_sheet/NOTE.md) | **Tsunami sheet on a measured profile**: three tsunamis over the digitised Kalpakkam transect; the sheet thins from 36 cm to 2 cm and fines landward, as measured, with the shore water level fitted to the thickness | High-energy events | 2004 Indian Ocean tsunami at Kalpakkam, Tamil Nadu |
| [67_orographic_rain_shadow](67_orographic_rain_shadow/NOTE.md) | **Orographic rain shadow**: a range rises between two coasts under a moist west wind; `[landformDynamics.orographic]` works out the rain from the surface (Smith and Barstad 2004): wet windward flank, dry lee, more erosion and sediment on the windward side | Landform dynamics · Tectonics | mid-latitude ranges across moist westerlies (Olympic Mountains) |
| [68_law_detachment_block](68_law_detachment_block/NOTE.md) | **Erosion law: detachment**: an uplifting block (rim at base level) cut by detachment-limited stream power; the steady-state reference for 69-75 | Landform dynamics · Tectonics | detachment-limited bedrock rivers (Howard and Kerby 1983) |
| [69_law_capacity_block](69_law_capacity_block/NOTE.md) | **Erosion law: capacity**: the same block with transport-limited rivers (`law = "capacity"`); slopes of the transport capacity (Whipple and Tucker 2002) | Landform dynamics · Tectonics | alluvial and gravel-bed mountain rivers |
| [70_law_linear_decline_block](70_law_linear_decline_block/NOTE.md) | **Erosion law: linear decline**: incision falls linearly with the load (`"linear_decline"`, Whipple and Tucker 2002 eq. 11); slopes add | Landform dynamics · Tectonics | the undercapacity model (Kooi and Beaumont 1994) |
| [71_law_parabolic_block](71_law_parabolic_block/NOTE.md) | **Erosion law: parabolic**: the load is tools and cover, most incision at half the capacity (`"parabolic"`); creep-fed heads stand high | Landform dynamics · Tectonics | tools and cover (Sklar and Dietrich 1998) |
| [72_law_abrasion_block](72_law_abrasion_block/NOTE.md) | **Erosion law: abrasion**: wear by the bed load in a channel W = (P A)^1/2 (`"abrasion"`, Gasparini et al. 2007) | Landform dynamics · Tectonics | bedrock abrasion by bed load (Sklar and Dietrich 2004) |
| [73_law_cover_block](73_law_cover_block/NOTE.md) | **Erosion law: cover**: exponential bed cover (`"cover"`, Turowski et al. 2007); channels at the transport slope | Landform dynamics · Tectonics | erosion-mill cover experiments (Sklar and Dietrich 2001) |
| [74_law_saltation_block](74_law_saltation_block/NOTE.md) | **Erosion law: saltation-abrasion** (`"saltation"`, Gasparini et al. 2007): no steady state at small drainage areas, heads rise to 2.4 km | Landform dynamics · Tectonics | saltation-abrasion (Sklar and Dietrich 2004) |
| [75_law_rock_units_block](75_law_rock_units_block/NOTE.md) | **Rock units**: the block of 68 rises through weak mudstone, hard sandstone and basement (`[[bedrock_unit]]`, `active_layer`); the relief follows the rock | Landform dynamics · Tectonics · Bedrock units | relief controlled by rock type (Hack 1957; Duvall et al. 2004) |
| [76_nonlinear_creep_ridge](76_nonlinear_creep_ridge/NOTE.md) | **Non-linear creep**: a ridge rising between channels held at base level, shaped by creep with a limit slope (`limit_slope`); matches the published steady state | Landform dynamics · Tectonics | soil-mantled hillslopes of the Oregon Coast Range (Roering et al. 1999) |
| [77_canyon_fed_slope_apron](77_canyon_fed_slope_apron/NOTE.md) | **Canyon-fed slope apron**: rivers from a rising mountain front plunge as hyperpycnal flows (`plunging_concentration`), bypass a shelf cut by a canyon and build an apron at the foot of the slope; without plunging the load stays on the slope, which fails (`[slope_failure]`) | Landform dynamics · Tectonics · Slope failure | hyperpycnal flows and slope aprons fed by small mountainous rivers (Mulder and Syvitski 1995; Mulder et al. 2003) |
| [78_producer_community_ramp](78_producer_community_ramp/NOTE.md) | **Producer community ramp**: orbitolines, corals and rudists grow as interacting populations (`[paleoEnvironment]`) on a subsiding ramp with a clay rain, with the published parameters of the Mola de Xert platform | Carbonates · Producer communities | Lower Aptian Mola de Xert platform, Maestrat Basin (Bitzer and Salas 2001) |
| [79_river_fed_carbonate_bay](79_river_fed_carbonate_bay/NOTE.md) | **River-fed carbonate bay**: six rivers drive a steady flow through a bay; their suspended clay and sand disperse and settle, harm a ramp and a reef community and leave the carbonate to the far ramp and a horst (`[paleoEnvironment.water]`, `[[paleoEnvironment.inflow]]`, `[paleoEnvironment.suspension]`) | Carbonates · Environment fields | Early Langhian Vallès-Penedès Basin (Gratacós et al. 2009) |
| [80_deflation_plain_lake](80_deflation_plain_lake/NOTE.md) | **Deflation plain and lake**: a strong west wind strips an alluvial plain to the lake level under a granule lag, blows the sand into a lake and lays loess beyond it (`[[paleoEnvironment.wind]]`, `[paleoEnvironment.aeolian]`) | Wind-blown sediment | deflation of alluvial plains, sand blown into a lake and proximal loess (Pye 1995; Tsoar and Pye 1987) |
| [81_half_graben_fan_delta_reef](81_half_graben_fan_delta_reef/NOTE.md) | **Half-graben fan deltas and reefs**: the river-fed bay of example 79 with reef builders and the environment of every step (`[paleoEnvironment.classes]`): shoreface off the fan deltas, reef and inner, mid and outer ramp by the wave bases of an epeiric basin | Carbonates · Environment classes | Early Langhian Vallès-Penedès Basin (Gratacós et al. 2009) |
| [82_half_graben_no_clastics](82_half_graben_no_clastics/NOTE.md) | **Half-graben without clastics**: the twin of 81 with the same rivers but no sediment; reef and ramp grow up to the mouths | Carbonates · Environment classes | the clastic shutdown of 81 (Gratacós et al. 2009) |
| [83_classed_community_ramp](83_classed_community_ramp/NOTE.md) | **Classed community ramp**: the Mola de Xert communities of example 78 with ramp zones by the wave bases and facies assemblages by the share rules of Clavera-Gispert et al. (2017) (`[[facies]]` `environments`) | Carbonates · Environment classes | interacting carbonate producers on a ramp (Bitzer and Salas 2001; Clavera-Gispert et al. 2017; Burchette and Wright 1992) |
| [84_beach_fed_dune_field](84_beach_fed_dune_field/NOTE.md) | **Beach-fed dune field**: an onshore wind blows a dry beach into slab dunes, the supply limited by the fetch from the swash line (`critical_fetch`) | Wind-blown sediment · Environment classes | foredunes fed by a beach (Bauer and Davidson-Arnott 2003; Delgado-Fernandez 2010) |
| [85_sand_sea_damp_sheets](85_sand_sea_damp_sheets/NOTE.md) | **Sand sea and damp sand sheets**: slab dunes on a dry sand sea and sand sheets on a flat at the water table | Wind-blown sediment · Environment classes | dunes and sand sheets by sand supply and water table (Kocurek and Nielson 1986; Kocurek and Lancaster 1999) |
| [86_outwash_loess_blanket](86_outwash_loess_blanket/NOTE.md) | **Outwash loess blanket**: wind deflates an outwash plain, a lake traps the sand and the silt settles as loess on a rock upland downwind | Wind-blown sediment · Environment classes | loess downwind of outwash plains (Pye 1995; Tsoar and Pye 1987) |
| [87_strike_slip_offset_drainage](87_strike_slip_offset_drainage/NOTE.md) | **Strike-slip offset drainage**: the north half of a gullied slope moves 340 m east in 10 ka; the gullies are offset, ponded against shutter ridges and then cut straight across the fault | Strike-slip · Horizontal motion · Landform dynamics | Wallace Creek, San Andreas fault (Sieh and Jahns 1984) |
| [88_migrating_flexural_foredeep](88_migrating_flexural_foredeep/NOTE.md) | **Migrating flexural foredeep**: a thrust belt moves 200 km over its foreland in 20 Ma and its foredeep and forebulge travel with it on a general plate (Te 25 km, broken sides) | Tectonics · Flexure · Horizontal motion · Landform dynamics | foreland basins of the diffusion and flexure model of Flemings and Jordan (1989) |
| [89_margin_trajectories_wheeler](89_margin_trajectories_wheeler/NOTE.md) | **Margin trajectories and Wheeler diagram**: rivers build deltas on a subsiding shelf through three sea-level cycles of 10 Myr; `[sequence]` measures a dip section and three wells every 0.1 Myr (shoreline and shelf-edge trajectory classes, dA and dS, stacking, deposit per unit width, Wheeler data) | Landform dynamics · Tectonics · Sequence | the quantitative stratigraphic analysis of Ding et al. (2019) |
| [90_wave_fronts_shoal_breakwater](90_wave_fronts_shoal_breakwater/NOTE.md) | **Wave fronts over a shoal and a breakwater**: in a storm of 24 hours a 2 m, 8 s swell crosses a ramp with a submerged shoal and a breakwater with a 150 m gap; `[wave_fronts]` refracts, shoals, focuses and diffracts it, with bottom friction and breaking | Waves · Landform dynamics | the Huygens wave fronts of Tetzlaff (2005) |
| [91_fuzzy_carbonate_platform](91_fuzzy_carbonate_platform/NOTE.md) | **Fuzzy-rule carbonate platform**: a ramp with a bank and a muddy river; four `[[fuzzy_rule]]`s give the growth rate from water depth, wave energy and clastic rate | Growth · Waves · Landform dynamics | the fuzzy-logic modelling of Nordlund (1999) |
| [92_light_factory_mosaic](92_light_factory_mosaic/NOTE.md) | **Light-driven factory mosaic**: three factories grow by light on a ramp under a rising sea, where the CarboCAT automaton lets them hold the node | Growth · Carbonate platform | the CarboCAT model (Burgess 2013) as rebuilt in CarboKitten (Hidding et al. 2026) |
| [93_exposed_factory_cycles](93_exposed_factory_cycles/NOTE.md) | **Exposed factory cycles**: Model Run 2 of CarboCAT, three factories on a subsiding platform under two eustatic cycles; dry nodes stay dormant and each factory is barred below its light limit | Growth · Carbonate platform | CarboCAT Model Run 2 (Burgess 2013) |
| [94_active_layer_ramp](94_active_layer_ramp/NOTE.md) | **Carbonate ramp with an active layer**: the baseline run of CarboKitten; what three factories make moves down the slope in a loose layer, stocked by breakdown of the deposit, and settles with a 100-year half-life | Growth · Carbonate platform | CarboKitten baseline run (Hidding et al. 2026) |
| [95_trade_wind_atoll](95_trade_wind_atoll/NOTE.md) | **Trade-wind atoll** (our own set-up): a flat-topped volcanic cone subsides under greenhouse sea-level cycles; three light factories feed an active layer that drifts west with the trade-wind waves, so the windward and leeward sides differ | Growth · Carbonate platform | own set-up; rates of Hidding et al. (2026) and Burgess (2013) |
| [96_keep_up_factory_statistics](96_keep_up_factory_statistics/NOTE.md) | **Keep-up factories and their facies statistics**: Model Run 1 of CarboCAT; three factories under a steady rise share the grid, and the log gives completeness, progradation/aggradation, transition probabilities and a thickness test | Growth · Carbonate platform | CarboCAT Model Run 1 (Burgess 2013) |
| [97_central_luconia_platform](97_central_luconia_platform/NOTE.md) | **Central Luconia platform**: a Miocene isolated platform under the sea-level curve of Henglai et al. (2024); three light factories, an active layer and pelagic rain build the platform and its flanks | Growth · Carbonate platform | Henglai et al. (2024), CarboKitten Luconia case (Hidding et al. 2026) |
| [98_onshore_island_progradation](98_onshore_island_progradation/NOTE.md) | **Onshore transport and carbonate islands**: half of what three factories make in water shallow enough for the waves to entrain it is carried landward along refracted paths and laid near sea level, building islands that prograde (Case 5 of Xi and Burgess 2022) | Growth · Carbonate platform | Xi and Burgess (2022), Burgess et al. (2001) |
| [99_luconia_platform_seismic](99_luconia_platform_seismic/NOTE.md) | **Luconia platform to seismic**: the platform of example 97 with its central dip section taken through textures, compaction, diagenesis and rock physics to two synthetic seismic sections, compared zone by zone with the CarboSeis base case (`[carbonatePlatform.seismic]`) | Carbonate platform · Synthetic seismic | CarboSeis base case (Li and AlKawai 2026) |
| [100_downslope_carried_facies](100_downslope_carried_facies/NOTE.md) | **Carried facies down the steepest slope**: Model Run 3 of Burgess (2013), the run of example 96 with 0.75 of the euphotic and 0.25 of the oligophotic production carried down the slope by the steepest-slope flows of CarboCATLite and laid as facies of their own (`downslope_transport`) | Carbonate platform · Facies statistics | Burgess (2013), CarboCATLite |
| [101_current_swept_horst](101_current_swept_horst/NOTE.md) | **Current-swept platform on a horst**: Model run 1 of Masiero et al. (2020), an isolated platform on a horst with sinking hanging walls, a current that carries fine grains in suspension and coarse ones as bedload, and gravity flows after Lobyte3D (`cross_platform_transport`) | Carbonate platform · Gravity flows | Masiero et al. (2020), the 2025 CarboCAT, Burgess et al. (2019) |
| [102_backstepping_isolated_platform](102_backstepping_isolated_platform/NOTE.md) | **Backstepping isolated platform**: a round isolated platform under a fast relative rise with half of what each factory makes carried off by a current; the platform top is tracked and its backstep measured (`platform_trajectory`, `covered_nodes`) | Carbonate platform · Gravity flows | Wang, Burgess and Rankey (2026; forcing and factories), the 2025 CarboCAT parameter file |
| [103_reef_rubble_ramp](103_reef_rubble_ramp/NOTE.md) | **Reef and rubble ramp**: the ramp of example 94 with a reef whose framework breaks down to rubble, tidal reworking above sea level and reef nodes abandoned when they make too little (`breaks_down_to`, `reworked_above_sea`, `abandon_below`) | Carbonate platform | Hidding et al. (2026; the CarboKitten options, our own forms) |
| [104_mixed_shelf_lagoon](104_mixed_shelf_lagoon/NOTE.md) | **Mixed shelf lagoon**: a shelf lagoon behind a carbonate margin with mud raining from the coast, production limited by the carbonate the water brings from the open sea, and soil on exposed tops (`clastic_tolerance`, `supply_mixing`, `soil_rate`) | Carbonate platform · Pelagic rain | Broecker and Takahashi (1966), Demicco and Hardie (2002), Woolfe and Larcombe (1999) |
| [105_solver_wave_ramp](105_solver_wave_ramp/NOTE.md) | **Runge-Kutta ramp with two wave fields**: the ramp of example 94 with the Runge-Kutta active layer, production above the loose layer, a tabulated depth profile, a production window and an onshore and a longshore wave field (`transport_solver`, `loose_in_depth`, `depth_table`, `drift_fields`) | Carbonate platform | Hidding et al. (2026; the CarboKitten v0.7-0.8 options, our own forms) |
| [106_fault_block_couplings](106_fault_block_couplings/NOTE.md) | **Platform on an active fault block**: the factories of example 94 on a floor cut by a normal fault, with compaction and flexure, and variants leaving out each coupling and all three (`[[fault]]`, `[compaction]`, `[flexure]` with `[carbonatePlatform]`) | Carbonate platform | Bosence (2005); Okada (1992); Sclater and Christie (1980) |
| [107_bahama_bank_supply](107_bahama_bank_supply/NOTE.md) | **Bahama Bank mud from measured inputs**: bank mud limited by the carbonate the bank water brings from the open sea, every value from Broecker and Takahashi (1966), with variants for their uncertainty (`supply_mixing`, `supply_yield`, `depth_table`) | Carbonate platform | Broecker and Takahashi (1966) |
| [108_luconia_measured_inputs](108_luconia_measured_inputs/NOTE.md) | **Central Luconia platform from measured inputs**: the platform of example 97 with the production, subsidence and background mud Kosa et al. (2015) set for Central Luconia and the Morley et al. (2021) sea level, variants with the Haq eustasy, no eustasy and deeper production; compared with the wells and seismic, misfit stated (`depth_table`, `[[tectonics]]`) | Carbonate platform | Henglai et al. (2024); Kosa et al. (2015); Zampetti et al. (2004) |
| [109_luconia_fitted_drowning](109_luconia_fitted_drowning/NOTE.md) | **Central Luconia platform fitted to its drowning**: example 108 from the observed Base Carbonate high to 11.5 Ma, with slope failure, the late subsidence pulse and one tuned value, the onset of a 15-fold clay rise, fitted to the observed argillaceous top; scored on eight fitted measures and one held out on this platform, three measures of another platform reported apart, a variant without the clay rise and one with a normal fault in place of the pulse (`[pelagic]` `time_curve`, `[slope_failure]`, `[[tectonics]]` `time_curve`, `[[fault]]`) | Carbonate platform | Henglai et al. (2024); Kosa et al. (2015); Zampetti et al. (2004) |
| [110_seaway_current_platform](110_seaway_current_platform/NOTE.md) | **Platform in a seaway current**: a far-field current through a seaway flows round and over an isolated platform; what the platform makes is entrained above the Shields threshold, carried by the flow and settled by grain size, against a variant without the current (`[paleoEnvironment.water]` `far_field_speed`, `current_field`, `shields_threshold`, `settling_from_grain_size`) | Carbonate platform | Masiero et al. (2020); Prager et al. (1996); Ferguson and Church (2004) |
| [111_turbid_bay_coral_limit](111_turbid_bay_coral_limit/NOTE.md) | **Turbid bay: corals limited by suspended sediment**: the river-fed bay of example 79 with a coral and a ramp factory; the coral factory makes less where the suspended load of `[paleoEnvironment]` passes 10 mg/L, against a variant without the limit (`suspended_sediment_response`) | Carbonate platform · Environment fields | Rogers (1990); Gratacos et al. (2009); Masiero et al. (2020) |

Each folder holds:

| File | Content |
|---|---|
| `run.toml` | The run file |
| `maps/*.grid` | Bathymetry and any growth, tectonics, subsidence, stretching-factor or bedrock-unit base maps |
| `curves/*.toml` | Dispersion, carbonate and sea-level curves |
| `NOTE.md` | Setting, nearest analog and what to check (the numbers are approximate: most come from a single-precision run, `SEDARCH_PRECISION=32`; a note that says so gives those of the stored double-precision result, and runs with channels can take another way in the other precision) |
| `ensemble.toml` | (50, 51 and 65 only) The ensemble of the run file: its parameters and measures (51: and the observed targets) |
| `output/` | The result (`result.gridb`), the run log (`run.log`) and the summary figure (`summary.png`); for 3 also `belts.png`; for 52 also the synthetic seismic (`*.sgy`), wells (`*.las`) and their figure (`seismic.png`); for 53 the wells and the provenance figure (`provenance.png`); for 54 the wells and the facies figure (`facies.png`); for 57 the exported files (`model.grdecl`, `model.zmap`, `model.cps`, `model.csv`, `model.xyz`, `model_zmap/`, `model_cps/`) and `reservoir.png`; for 58 `budget.csv` and `budget.png`; for 59 `imported.png`; for 60 `sequence.csv` and `sequence.png`; for 61 `budget.csv` and `budget.png`; for 67 `rain.png`; for 68-75 `law.png`; for 76 and 77 `slope.png`; for 78 `environment.png`; for 79 `fields.png`; for 80 `aeolian.png`; for 81-86 `classes.png`; for 87 `offset.png`; for 88 `foredeep.png`; for 89 `sequence.csv`, `sections.csv`, `points.csv`, `wheeler.csv` and `wheeler.png`; for 90 `wavefronts.png`; for 91 `fuzzy.png`; for 92 `platform.png`; for 93 `cycles.png`; for 94 `ramp.png`; for 95 `atoll.png`; for 96 `stats.png`; for 101 `horst.png`; for 102 `carbonate_platform_top.csv` and `backstep.png`; for 103 `ramp.png`; for 104 `shelf.png`; for 62 `inverse.csv` (from `inverse.toml`); for 50, 51 and 65 the members (`ensemble/members.csv`, `ensemble/sensitivity.csv` or `ensemble/best.csv`, `ensemble/member_*/`) instead of a result |

## Running

From the `SedArch_Python_GUI_v2` folder:

```bash
python -m sedarch examples/04_birdsfoot_lobes/run.toml
python -m sedarch --ensemble examples/50_delta_supply_ensemble/ensemble.toml
python -m sedarch --ensemble examples/51_delta_calibration/ensemble.toml
```

or open the `run.toml` in the GUI. To run several at a time (four in parallel by default):

```bash
python examples/run_examples.py
```

```bash
python examples/run_examples.py -j 2 10_lagoon_ring 15_halfgraben_lake
```

An example with a `variants/` folder (106-109) runs each
`variants/<name>.toml` after the main run, one after another, into
`output/<name>/`.

With numba, carbonate-only runs take 7–90 s and runs with channels, faults or stream power
1–6 min each; the whole set takes about 45 min on four cores. Each result
(`output/result.gridb`) is 13–65 MB, about 1.2 GB for all 58.

## Checking the results

```bash
python examples/check_examples.py 10_lagoon_ring
```

prints measures to compare with the analog: deposit volume and area, maximum thickness,
net erosion, composition, shoreline advance or retreat, slope on the deposit, and (with
compaction) how far the horizons sank, (with faults) the fault subsidence
rate and area in the first and last step, (with lateral motion of faults)
how far the base and a mid-run layer moved, and (with flexure or thermal
subsidence) the final deflection and thermal subsidence. It also
writes `output/summary.png` with:

- the initial and final surface with the shoreline
- a net-thickness map and a composition map
- west–east and south–north sections coloured by composition, with time lines every
  10 ka

Without names it checks every example that has a result. In the GUI, open the run file,
run it, and the Check tab shows these measures next to the example's `NOTE.md`; the Batch
Run tab runs several examples at a time.

## Structure analysis

```bash
python examples/structure_analysis.py 38_trishear_folded_layers --x 6 12
```

`structure_analysis.py` measures folds, thrusts and erosion along a west–east row
(default: the middle of the grid; `--row y` in m): the largest dip of horizons from
the start to the end of the run (the forelimb), its width and the relief (within
`--x x0 x1` km), the largest `HORIZON_SHIFT`, where the largest throw of each step is
(which thrust slipped), `EXHUMATION` in 1 km bins and the strips of `FAULT_BURIED`. It
writes `output/structure.png` (not stored with the examples). On
`38_trishear_folded_layers` the oldest horizon has a forelimb of about 23.5° over
100 m and the surface about 8.4° over 300 m.

## Rebuilding the inputs

The inputs are made by `make_examples.py`. Edit the example there and rebuild:

```bash
python examples/make_examples.py 05_cuspate_wavefront
```

Without names it rebuilds all 60.

## Modelling notes

- Rivers take most of their load from the upland they cut into, so the river examples
  start from an upland about 40 m high falling to the coast at 4 km.
- Source sediment rates mainly control how fast closed basins (lakes, pull-aparts) fill.
- Deep water is kept inside the grid wherever waves are used; shallow water on the grid
  edge lets waves pile up or scour sediment against the boundary.
- `21_incised_valley_fill` is the Gironde at its real size (240 × 150 km). Its valley is
  given, from boreholes and seismic lines, and the run fills it; a river of the model
  cuts deep enough but only one cell wide.
- `06_tidal_funnel`, `21_incised_valley_fill` and `42_macrotidal_estuary` use the tide
  process (`[tide]`). The first is the Fly River delta at its real size (160 × 100 km), with
  its matches and misses and an assumed firmer older ground; the last is a small
  bay with weak currents.
- Tectonic movement is stored as cumulative uplift (`TECTONICS`), separate from the
  surfaces. A surface's present-day position is the stored surface plus the final
  uplift; `check_examples.py` does this for the sections and maps.
- Thermal subsidence is slow (a few centimetres per thousand years at most), so
  `27_flexural_sag_delta` runs for 200 ka in 5 ka steps to show it; its plate is thin
  (Te 1 km, flexural parameter about 5 km) so that the flexure is seen within the
  16 km grid. A stiffer plate spreads the load far beyond it.
- Lateral motion of faults moves whole cells: `28_offset_fan_belt` slips 20 m/ka
  (2 km in 100 ka) so that the offset spans many 100 m cells. The scripts take the
  composition of each layer from where it was written (`HORIZON_DX`, `HORIZON_DY`).
- Fault profiles (29–35) shape the ground motion across a fault; by default the
  layers of a column move together, so a fold shows in the growth strata deposited
  over it, not in the older layers. `[structure] fold_layers = true`
  (`38_trishear_folded_layers`) moves each buried layer by the displacement at its
  depth, so the older beds fold more tightly.
- Stream power (34–37, 47) cuts valleys only where dispersion on land is weak, so these
  examples give dispersion a small multiplier above sea level; they run 500 ka in
  10 ka steps so that the rivers have time to cut back into the rising range.
- The thrust load of `35_thrust_load_foredeep` bends a thin plate (Te 500 m,
  flexural parameter about 3 km) so that the foredeep fits in the grid; the load
  stops at the grid edges, so the plate bends less toward its north and south ends.
- The bedrock units of `47_cuesta_scarp_retreat` are fixed in the rock and rise
  with it, so their bases are set deep enough that uplift and erosion never cut
  below the lowest unit. Its transport capacity is high (10¹⁰), so the rivers cut
  as fast as the rock allows (detachment-limited) and the contrast of the units
  shows in the relief; most of the debris is carried off the grid. Compare with
  the same run without the `[[bedrock_unit]]` tables.
- `40_fan_delta_collapse` has its own grid (8 × 6 km, cells of 50 m) and takes
  about 15 minutes. `check_examples.py` measures the slopes of the front, the
  slope and the apron, the thickness and the volume of the failures
  (`fandelta.png`).
- `50_delta_supply_ensemble` stores no result of its own: its test compares
  `output/ensemble/members.csv` and `sensitivity.csv` (built from the 40
  members, which keep only their logs and measures). Its base run file runs
  alone as any other (`python -m sedarch examples/50_delta_supply_ensemble/run.toml`).
- `51_delta_calibration` is a twin experiment: its observations (the target
  values in `ensemble.toml` and `maps/observed_isopach.grid`,
  `maps/observed_top.grid`) come from its own run file with known values,
  made by `python examples/make_examples.py --truth python -m sedarch`. Its test
  compares `members.csv` and `best.csv`. Measures at a single well are not
  used as targets: the delta lobes move with any change of the values, so a
  point measure jumps from run to run, and a local search cannot follow it.
- `52_synthetic_seismic_margin` writes `dip_line.sgy`, `strike_line.sgy`
  and three `.las` wells next to its result; its test compares them too.
  `check_examples.py` reads them back, makes velocity and density again
  from the logged porosity and fractions, and the trace again from the
  logged impedance, and draws `output/seismic.png`. The wavelet (250 Hz)
  is that of high-resolution shelf seismic; at 30 Hz, the usual
  exploration band (`--set synthetic.frequency=30 --set
  synthetic.sample_interval=2`), the 46 m at the slope well show as three
  or four broad loops instead of its beds.
- `53_rift_provenance_fans` names its sources in `[provenance]`: the
  basement (`bedrock`: the footwall scarp and dip slope eroded and
  reworked), the axial river, the two footwall fans (one name, one
  source) and the dip-slope stream. The result adds `PROV_BEDROCK`,
  `PROV_AXIAL`, `PROV_FOOTWALL` and `PROV_DIPSLOPE` to every step, the
  wells `PROV_` curves, and the log the volume of each source.
  `check_examples.py` draws `output/provenance.png` (the deposit and the
  sections coloured by source, the source logs of the wells). Removing
  `[provenance]` gives the same run to roundoff (the channel paths,
  sensitive to roundoff, move a little). Try `--measures` with a
  `[[measure]]` that has `sources = "axial"`.
- `54_shoreface_facies_cycles` classes the deposit of every step with six
  `[[facies]]` rules, tried in order: above sea level sandy (fluvial
  channel) or not (floodplain); within 10 m of sea level and half sand
  or more (shoreface); within 25 m and a fifth sand or more (offshore
  transition); deeper sand beds of 5 cm or more (shelf sand); the rest
  (offshore mud). Channel, shoreface and shelf sands are `net = true`.
  The result adds `FACIES` to every step and, after the last,
  `NET_TO_GROSS`, `NET_THICKNESS`, `CONNECTED_FRACTION` and `NET_BODY`;
  the log gives the volume of each facies and the net bodies, the wells
  a `FACIES` curve. `check_examples.py` classes the deposits again from
  the `SED` maps and water depths, counts the net bodies again and
  draws `output/facies.png` (net-to-gross and connected-fraction maps,
  the facies logs of the wells, sections by facies and by body).
  Removing `[[facies]]` gives the same result without those maps. Try
  other rules, e.g. a sand cutoff of 0.7 for the shoreface, and see the
  net-to-gross and the connectivity change.
- `55_gulf_rift_checkpoints` writes checkpoints after steps 15, 30, 45
  and 60 (`output/result_15.ckpt` ...; 85 to 187 MB, so they are not
  stored with the example). Restart from one:
  `python -m sedarch --restart examples/55_gulf_rift_checkpoints/output/result_30.ckpt examples/55_gulf_rift_checkpoints/run.toml`
  cuts the result back to step 30 and runs steps 31 to 60 again, giving
  the same result and well log byte for byte. Add
  `--set time.step_count=70` to restart from `result_60.ckpt` and run on
  to 140 ka. Change a value of the run file
  (`--set "flexure.elastic_thickness=4000"`) and the restart is refused.
  `check_examples.py` lists the checkpoints with their step and the part
  of the result written up to them.
- Every run ends its log (`output/run.log` when run by
  `run_examples.py`) with the stability table: what each explicit scheme
  needed and used, the diffusion number against its limit, the calls cut
  short by a cap and warnings. Slope and wave dispersion keep the
  explicit limit 0.25 by default; only `42_macrotidal_estuary` warns (its
  tides reach the cap of passes in 7 steps). `56_ria_stability_control`
  shows the settings: delete its `[stability]` table and the number
  reaches 0.25, about twice as many ties turn round (by up to 0.94 m
  against 0.80 m) and the tides stop at their cap of 2000 passes in 3
  steps, with a warning; add `--set
  stability.cap_factor=1 --set 'stability.on_limit="stop"'` and the run
  stops at step 4 with a message.
- `57_deltaic_reservoir_export` writes its final state to the reservoir
  and mapping formats (`export` in the run file): `model.grdecl`, a
  corner-point grid of 160 × 100 × 12 cells to open in Petrel, ResInsight
  or OPM; `model.zmap` and `model.cps` with every horizon in `model_zmap/`
  and `model_cps/`; `model.csv` (one row per node and layer) and
  `model.xyz` (horizon points). `check_examples.py` reads them all back
  (corner depths within 0.5 mm of the horizons, porosity within 5e-5 of
  the Athy law again, facies, net and sources as in the result) and draws
  `reservoir.png`.
- `58_shelf_sediment_budget` writes `budget.csv` (`[budget]`): one row
  per step and process with the change of each grain class above the
  basement. Sediment a process takes from the basement counts as its
  gain (the basement is as thick as needed), so the waves and dispersion
  gain what they cut from the old shelf. `check_examples.py` checks the
  rows, the run totals against the log and the classes against the final
  layers of the result, and draws `budget.png`.
- `59_imported_fault_interpretation` keeps its interpretation exports in
  `interpretation/` (world coordinates: `faults.csv`, `fault_sticks.xyz`,
  `cover_base_depth.xyz`) and its grid in `[grid]` (`xorigin`, `yorigin`,
  `rotation`). `check_examples.py` reads the files again, places them on
  the grid and checks that the faults moved the ground along the imported
  traces and that the cover is at the surface where the imported base
  puts it; it draws `imported.png`.
- `60_shelf_systems_tracts` writes `sequence.csv` (`[sequence]`): one
  row per step with the sea level, the relative sea-level change at the
  shoreline, the land area, the shoreline length and move, the tract and
  the key surface. `check_examples.py` checks every tract against the
  rules, works out the land area again from the result, checks the
  `SYSTEMS_TRACT` maps, compares the tracts with those
  `strat_analysis.py` picks along the dip section through the river, and
  draws `sequence.png`.
- The cemented grains of `49_cemented_platform_top` are a class of their own
  (SED5) with a diameter of 10 m, so that transport hardly moves them; the
  result layers keep the composition they had when written, so the cement
  shows in `CEMENT_MAP` (per step) and `CEMENT_FRACTION` (after the last step),
  not in the SED fractions. Compare with the same run without `[cementation]`.
- `87_strike_slip_offset_drainage` and `88_migrating_flexural_foredeep`
  move the ground with `[[horizontal_motion]]`. For 87
  `check_examples.py` measures the offset of the gullies and follows the
  steepest descent from each upstream gully across the fault in every
  step (`offset.png`). For 88 `[[tectonics]]` puts in the bend of the
  plate under the starting belt (`[flexure]` carries only the change of
  load); it compares the whole deflection with the 2-D line-load solution
  summed over the whole load and follows the foredeep low against the
  thrust velocity (`foredeep.png`).
- `89_margin_trajectories_wheeler` writes `sections.csv`, `points.csv`
  and `wheeler.csv` (the dip sections and points of `[sequence]`).
  `check_examples.py` takes the trajectory and stacking classes over
  0.5 Myr windows, compares them with those of Ding et al. (2019, Fig. 7)
  and draws `wheeler.png` (the Wheeler diagram, the trajectories and
  dA - dS).
- `90_wave_fronts_shoal_breakwater` writes `WAVE_HEIGHT`.
  `check_examples.py` compares the energy lost with the energy coming in,
  the open-coast heights with linear shoaling and the breaker with the
  Miche limit; it measures the focusing behind the shoal and the
  shelter behind the breakwater (`wavefronts.png`).
- `91_fuzzy_carbonate_platform`: `check_examples.py` works out the rule
  rate from the fields of the first step and compares it with the
  carbonate grown; it gives the mean rate by setting (exposed,
  sheltered, dim, muddy) and the bank top (`fuzzy.png`).
- `92_light_factory_mosaic`: `check_examples.py` solves the light ODE
  of each factory apart (scipy) and compares it with the first step, gives
  the shares of the automaton, the depth to which the ramp keeps up
  against the mean-field rate of the mosaic, and the factories of the
  deposit by depth (`platform.png`).

- `93_exposed_factory_cycles`: `check_examples.py` counts the measures of
  Table 3 of Burgess (2013) as the CarboCAT code does (completeness 0.29
  against 0.42, progradation/aggradation 0.059 against 0.10, end water
  3.1-29.6 m against 15-35 m) and checks that dry nodes stay dormant and
  no factory lives below its light limit.

- `94_active_layer_ramp`: `check_examples.py` checks the mass of the
  active layer (made + taken back = settled + loose to 1e-6 km3) and the
  loose layer against (r + P) t / ln 2 (14.2 mm both), and shows the
  shallows exporting to the flank (0-10 m: 2.716 km3 made, 2.613 kept);
  a flat-topped platform with a 2.5-degree flank builds out over the
  ramp (`ramp.png`).
- `95_trade_wind_atoll`: `check_examples.py` checks the mass of the
  active layer, the dry nodes kept dormant at the lows, and the windward
  and leeward halves (deposit, sediment, steepest flank dip, reach of the
  platform top); it draws `atoll.png` (a west-east section and the water
  depth at the last highstand).
- `96_keep_up_factory_statistics`: `check_examples.py` repeats the facies
  statistics of the log, counts the nodes held by each factory and the
  water at the end, and draws `stats.png` (the factories through time,
  the facies laid along y = 25, the unit thicknesses at the centre
  against the exponential).
- `97_central_luconia_platform`: `check_examples.py` checks the mass of
  the active layer, gives the thickness laid at the centre in the main
  run, the area of the platform top through time, the exposures of the
  centre and the falls that expose most of the top, when the centre
  drowned, the factory shares and the steepest flank dip; it draws
  `luconia.png` (a section through the centre with the factories).
- `98_onshore_island_progradation`: `check_examples.py` repeats the
  statistics and onshore-transport lines of the log, gives the share of
  the second-half deposit laid subtidally, intertidally and
  supratidally and the land at the end, and draws `islands.png` (the
  water depth at the end, the facies along x = 15 through time, the
  depth class through time).
- `99_luconia_platform_seismic`: `check_examples.py` prints the zone
  table of `carbonate_zones.csv` beside the CarboSeis base case and draws
  `seismic.png` (impedance and dominant texture in depth, the level-1
  and level-2 sections in time).
- `100_downslope_carried_facies`: `check_examples.py` repeats the
  statistics lines of the log, gives the share of the map laid as
  carried facies against the 10 % of Burgess (2013, Model Run 3) and
  draws `stats.png` (factories on the grid, the facies along y = 25 with
  the carried ones pale, the unit thicknesses at the centre).
- `101_current_swept_horst`: `check_examples.py` gives the deposit of
  each sediment in the windward basin, on the horst and in the leeward
  basin, what the currents and the gravity flows laid in each, the reef
  share on the two crests, and draws `horst.png` (west-east section by
  dominant sediment, map of the carried deposit).
- `102_backstepping_isolated_platform`: `check_examples.py` reads
  `carbonate_platform_top.csv` and gives the number of platform-top
  areas and the largest one through time, the backstepping time,
  distance and metric (BsT, BsD, BsM), and draws `backstep.png` (areas
  and largest area through time, south-north section by dominant
  sediment).
- `103_reef_rubble_ramp`: `check_examples.py` checks the mass of the
  active layer (made + taken back = settled + loose), compares the loose
  layer with (r + P) t / ln 2, gives what is made and laid by water
  depth and the deposit by sediment (the rubble included), and draws
  `ramp.png`.
- `104_mixed_shelf_lagoon`: `check_examples.py` gives what is laid by
  class in four zones across the shelf with the clastic share, the mean
  carbonate supply share and the soil, and draws `shelf.png` (section by
  dominant class; supply share and soil across the shelf).
- `105_solver_wave_ramp`: `check_examples.py` checks the mass of the
  active layer, gives the least loose value, what is made and laid by
  water depth and the deposit by sediment, and draws `ramp.png`.
- `106_fault_block_couplings`: `check_examples.py` gives the fault
  subsidence, flexure and compaction, and for the run and its four
  variants what is made and laid and the water depth and shares kept up,
  drowned and euphotic on the footwall and the hanging wall, and draws
  `coupling.png`.
- `107_bahama_bank_supply`: `check_examples.py` gives, for the run and
  its three variants, the mean mud on the bank and the mud and supply
  share across it against Broecker and Takahashi (1966), and draws
  `bahama.png`.
- `108_luconia_measured_inputs`: `check_examples.py` gives, for the run
  and its three variants, the thickness, platform top area through time,
  exposures, drowning, relief and flank dips against Henglai et al.
  (2024) and Zampetti et al. (2004), and draws `luconia_measured.png`.
- `109_luconia_fitted_drowning`: `check_examples.py` scores the run,
  its variant without the clay rise and the one with a fault in place of
  the late subsidence pulse at the well on eight fitted measures
  (thickness, age of the top, argillaceous top, shale cover, clean
  platform, exposure, area, backstepping) and one held out (last
  exposure) of the platform of Henglai et al. (2024), reports flank dip,
  shed carbonate and early relief of the platform of Zampetti et al.
  (2003, 2004) apart (not scored), and draws
  `luconia_fitted.png`.
- `110_seaway_current_platform`: `check_examples.py` gives, for the run
  and its variant without the current, the flow of the first step over
  and beside the platform, the sediment laid and carried upstream, on the
  platform and in the lee, the platform top and the middle row, and draws
  `seaway.png`.
- `111_turbid_bay_coral_limit`: `check_examples.py` gives, for the run
  and its variant without the table, the coral and ramp made in water of
  0-10, 10-30, 30-100 and over 100 mg/L of suspended sediment (mean over
  the run), and draws `turbid.png`.
