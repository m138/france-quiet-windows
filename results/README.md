# Result files

Tables and figures are those of the article (Tables S1-S31 and Figures S1-S5 are in its supplementary material). Version 1.0.0 of this repository used an earlier table numbering. Tables S1, S2 and S11 contain no calculated values from the scripts, and Figures 1, 5a, S2 and S5 are drawn from building and road data that are not included. Numbers of dwellings are rounded in the article.

| File | Used in | Script | Content |
|---|---|---|---|
| `city_ci.csv` | Table 1 | `city_ci.py` | Share of dwellings without a window on a quiet side by city, with 95% confidence intervals (buildings resampled), the 55 dB threshold, and the split by whether the building has a façade below 50 dB |
| `decomposition.csv` | Table 1, Fig. 2 | `checks.py` | Same share by city, divided by whether the building has a façade below 50 dB (noquiet_bldg_quiet, noquiet_bldg_none) |
| `ci.csv` | Table 1, Sections 3.1, 3.3 and 3.4 | `ci.py` | Six-city means with confidence intervals, minimum and maximum over the cities |
| `noise_cut.csv` | Table 2, Fig. 3a | `noise_cut.py` | Share of dwellings without a window on a quiet side after uniform reductions of 1 to 10 dB |
| `groups.csv` | Table S3, Section S8 | `comfort.py` | Share by dwelling and neighborhood attributes |
| `income_adjusted.csv` | Section S8 | `adjust.py` | Differences by neighborhood income after adjustment |
| `comfort_noise.csv` | Table S3 | `comfort_noise.py` | National summer comfort rating and share of dwellings without a window on a quiet side, by city |
| `comfort_recalc.csv` | Section S3 | `comfort_recalc.py` | Same comparison with the rating recalculated from its published criteria |
| `cross_ventilation.csv` | Table S4 | `windows.py` | Cross-ventilation with only quiet windows open |
| `quiet_window_area.csv` | Section S3 | `windows.py` | Dwellings by area of window on quiet sides |
| `building_type_effect.csv` | Section 3.5 | `windows.py` | Effect of a noise reduction by whether the building has a quiet façade |
| `wall_assignment.csv` | Section S3 | `checks.py` | Ways of assigning a façade to a window |
| `duplicates.csv` | Section S3 | `checks.py` | Results after removing repeated certificates |
| `low_value.csv` | Section S3 | `checks.py` | Results with other values for façades below the lowest band of the map |
| `rotation.csv` | Section S3 | `windows.py` | Observed orientation compared with rotated orientations |
| `lyon_banding.csv` | Section S3 | `checks.py` | Lyon: continuous values against 5 dB bands |
| `sample_representativeness.csv` | Section S6.3 | `attributes.py` | Sample for the indoor temperature simulation compared with all records |
| `sample_representativeness_by_city.csv` | Section S6.3 | `attributes.py` | Same comparison by city |
| `lost_cooling_by_city.csv` | Table S29 | `cut_summary.py` | Cooling lost to noise by city |
| `building_level_cooling.csv` | Section 3.4, Table S31 | `building_summary.py` | Indoor temperature, degree-hours and lost cooling hours when window opening is judged by dwelling and by building, for dwellings without a quiet window in buildings with a façade below 50 dB (`hidden`), all dwellings without a quiet window, and all dwellings |
| `building_level_opening.csv` | Section 3.4, Table S31 | `building_opening.py` | Overestimate of cooling by the building-level assessment: interval that includes the error of the measured cooling, and the value with survey-based window opening. The values of `step` differ slightly from `building_level_cooling.csv`, because they use the rooms of `rooms_rank.py` |
| `building_level_sample.csv` | Section S17, Table S31 | `building_summary.py` | Number of sampled dwellings and share of all records for the same groups |
| `room_cut_summary.csv` | Tables 2 and S8, Fig. S4 | `cut_summary.py` | Room temperature by city, dwelling group and size of the noise reduction (var = opening, sc = scenario) |
| `behaviour_lyon.csv` | Section S7 | `cut_summary.py` | Lyon: window opening that changes gradually with noise |
| `behaviour_measured.csv` | Table 2, Figs. 3b and S4 | `behaviour_measured.py` | Room temperature with survey-based window opening |
| `behaviour_heat.csv` | Table 2 | `behaviour_heat.py` | Degree-hours and hours above 28 °C for the ways of opening windows |
| `behaviour_sensitivity.csv` | Section S7 | `behaviour_sens.py` | Other curves for window opening by noise |
| `window_states.csv` | Table S9, Fig. 3c | `states.py` | Share of dwellings by window state before and after a noise reduction |
| `window_state_changes.csv` | Table S10 | `states.py` | Changes between window states with a 5 dB reduction (same threshold of each dwelling before and after) |
| `window_state_changes_independent.csv` | Table S10 | `states_indep.py` | Same changes when windows are decided independently before and after |
| `behaviour_measured_survey160.csv` | Section S7 | `behaviour_measured.py (SURVEY=160)` | Same as behaviour_measured.csv with the subsample of 160 survey respondents |
| `window_states_survey160.csv` | Section S7 | `states.py (SURVEY=160)` | Same as window_states.csv with that subsample |
| `window_state_changes_survey160.csv` | Table S10 | `states.py (SURVEY=160)` | Same as window_state_changes.csv with that subsample |
| `window_state_changes_independent_survey160.csv` | Table S10 | `states_indep.py (SURVEY=160)` | Same as window_state_changes_independent.csv with that subsample |
| `opening_uncertainty.csv` | Sections 3.5 and S6.1 | `opening_uncertainty.py` | Intervals that include the error of the measured cooling. The column "value" is for an opening of 13%, not for the main calculation (5%) |
| `three_openings.csv` | Table S6 | `three_openings.py` | Effect of a 5 dB reduction for three measured values used to fit the opening |
| `regainers.csv` | Section S6.3 | `three_openings.py` | Dwellings that gain access to a quiet window: reduction in indoor temperature |
| `recovery_threshold_lyon.csv` | Section S6.4 | `recovery.py` | Lyon: fraction of lost cooling recovered by noise threshold |
| `recovery_consistency.csv` | Section S6 | `recovery.py` | Fraction of lost cooling recovered under different conditions |
| `recovery_decomposition.csv` | Section S6.3 | `recovery.py` | Decomposition of the fraction recovered |
| `daytime_summary.csv` | Table S7 | `day_summary.py` | Daytime window opening and indoor temperature on heatwave nights, six-city means |
| `daytime_by_city.csv` | Table S7 | `day_summary.py` | Same by city |
| `day_opening.csv` | Section S6.1 | `day_opening.py` | Different openings by day and by night |
| `window_ach.csv` | Section S4 | `behaviour_heat.py` | Air change rates through open windows |
| `wind_sensitivity.csv` | Section S6.2 | `wind_summary.py` | Assumptions on wind |
| `night_wind.csv` | Section S6.2 | `wind_summary.py` | Night wind at the weather stations |
| `years_by_city.csv` | Section S6.2 | `years_summary.py` | Weather of 2019 to 2026, by city |
| `years_summary.csv` | Section S6.2 | `years_summary.py` | Same, six-city means |
| `hourly_effect.csv` | Section S6.2 | `behaviour_heat.py` | Effect by hour of the night |
| `hourly_mass_sun.csv` | Section S6.2 | `behaviour_heat.py` | Hourly temperatures with lighter buildings and without sun |
| `hour_profile_paris.csv` | Section S6.2 | `hour_profile.py` | Hourly difference of traffic noise from the nighttime mean, from the permanent counters in Paris (ODbL). Read by the indoor temperature scripts |
| `hourly_share_lyon.csv` | Section S6.2 | `hourly_noise.py` | Lyon: share of dwellings without a window on a quiet side by hour |
| `rooms_hourly_lyon.csv` | Section S6.2 | `rooms_hourly.py` | Lyon: indoor temperature with window opening decided hour by hour |
| `attributes.csv` | Section S8 | `attributes.py` | Room temperature by dwelling attribute |
| `within_home.csv` | Table S5 | `within_home.py` | Measured additional reduction in indoor temperature on well-ventilated nights (CNL1), within dwellings |
| `occupancy_dose.csv` | Table S5 | `occupancy_dose.py` | Same by occupancy and by size of the CO2 rise |
| `widen_cnl1.csv` | Table S5 | `widen_cnl1.py` | Same with wider criteria for the nights |
| `widen_sens.csv` | Section S4 | `widen_sens.py` | Checks of the wider sample |
| `validation_within.csv` | Section S5 | `validate4_within.py` | Calculated and measured night cooling (CNL1), quantities not used for fitting |
| `validation_joint.csv` | Section S5 | `validate4_within.py` | Openings refitted for other building structures |
| `calibration_cnl1.csv` | Section S4 | `calibrate_cnl1.py` | Calculated cooling by opening for the conditions of the CNL1 nights. Read by opening_uncertainty.py |
| `eplus_recalibration.csv` | Section S5 | `recalibrate.py` | Openings refitted with EnergyPlus |
| `eplus_recalibration_curve.csv` | Section S5 | `recalibrate.py` | Cooling by opening in EnergyPlus and in the calculation |
| `eplus_recalibration_within.csv` | Section S5 | `eplus_within.py` | Loss of cooling with both calculations fitted to the same measured value |
| `uk_model_check.csv` | Section S5 | `uk_model_check.py` | Room temperature calculation compared with the test houses in Loughborough, by room |
| `uk_model_nights.csv` | Fig. S3 | `uk_model_check.py` | Same by night |
| `uk_tracer_gas.csv` | Section S5 | `uk_model_check.py` | Ventilation rate from tracer gas and from the calculation |
| `roads_city_lyon_cont.csv` | Tables 3, S15, S16 and S25, Fig. 4b | `roads_city.py lyon cont` | Lyon: effect of a 5 dB reduction by ranking and treated length |
| `roads_city_lyon_cband.csv` | Section S10 | `roads_city.py lyon cband` | Same with the map of Lyon put into 5 dB bands |
| `roads_city_toulouse_band.csv` | Tables 3, S15 and S25, Fig. 4b | `roads_city.py toulouse band` | Toulouse: same |
| `roads_absolute_lyon.csv` | Table S30 | `roads_extra.py lyon cont` | Lyon: number of dwellings affected |
| `roads_absolute_toulouse.csv` | Table S30 | `roads_extra.py toulouse band` | Toulouse: number of dwellings affected |
| `roads_threshold_lyon.csv` | Tables S17 and S27 | `roads_extra.py lyon cont` | Lyon: rankings made for each noise threshold |
| `roads_threshold_toulouse.csv` | Table S17 | `roads_extra.py toulouse band` | Toulouse: same |
| `roads_traffic_toulouse.csv` | Table S19 | `roads_extra.py toulouse band` | Toulouse: sound power of segments without traffic counts changed |
| `roads_traffic30_toulouse.csv` | Table S19, Section S15 | `roads_multi.py toulouse band` | Same, 30 random draws |
| `roads_multi_lyon.csv` | Table S18, Fig. 5 | `roads_multi.py lyon cont` | Lyon: rankings that consider several thresholds |
| `roads_multi_toulouse.csv` | Table S18 | `roads_multi.py toulouse band` | Toulouse: same |
| `roads_val_lyon.csv` | Section S13 | `roads_val.py lyon cont` | Prespecified evaluation, Lyon |
| `roads_val_toulouse.csv` | Section S13 | `roads_val.py toulouse band` | Prespecified evaluation, Toulouse |
| `roads_val_marseille.csv` | Tables 4 and S21 | `roads_val.py marseille band` | Prespecified evaluation, Marseille |
| `roads_val_rennes.csv` | Tables 4 and S21 | `roads_val.py rennes band` | Prespecified evaluation, Rennes |
| `roads_length_lyon.csv` | Tables S24, S26 and S27, Fig. 4a and c | `roads_length.py lyon cont` | Treated lengths of 5%, 10% and 20%, Lyon |
| `roads_length_toulouse.csv` | Tables S24, S26 and S27, Fig. 4a and c | `roads_length.py toulouse band` | Same, Toulouse |
| `roads_length_marseille.csv` | Tables 4, S24, S26 and S27, Fig. 4a | `roads_length.py marseille band` | Same, Marseille |
| `roads_length_rennes.csv` | Tables 4, S24, S26 and S27, Fig. 4a | `roads_length.py rennes band` | Same, Rennes |
| `roads_robust_lyon.csv` | Table S28 | `roads_robust.py lyon cont` | Checks on the comparison with the noisy-roadside rankings, Lyon: distance that counts as roadside, and adjustment to the noise map |
| `roads_robust_toulouse.csv` | Table S28 | `roads_robust.py toulouse band` | Same, Toulouse |
| `roads_robust_marseille.csv` | Table S28 | `roads_robust.py marseille band` | Same, Marseille |
| `roads_robust_rennes.csv` | Table S28 | `roads_robust.py rennes band` | Same, Rennes |
| `lyon_road_priority.csv` | Section S12 | `roads.py` | Lyon: rankings and dwellings that gain access to a quiet window |
| `lyon_road_select.csv` | Section S12 | `roads2.py` | Lyon: treatment of all roads or of roads by speed limit |
| `lyon_speed_history.csv` | Table S20 | `roads.py` | Lyon: history of the 30 km/h limit and effect of a 3 dB reduction |
| `lyon_road_split.csv` | Section S10 | `roads2.py` | Lyon: ranking from half of the buildings, evaluated on the other half |
| `lyon_road_rank_metrics.csv` | Section S10 | `roads3_f005.py` | Lyon: several measures of the effect by ranking |
| `lyon_road_split_heat.csv` | Table S13 | `roads3_f005.py` | Lyon: same for degree-hours with split halves |
| `lyon_road_threshold.csv` | Section S11 | `roads2.py` | Lyon: 55 dB threshold |
| `lyon_road_rooms.csv` | Section S9 | `road_rooms_summary.py` | Lyon: indoor temperature by ranking |
| `roads_A_difference.csv` | Table S12 | `roads4.py` | Lyon: difference between rankings with intervals |
| `roads_B_out_of_sample.csv` | Table S13 | `roads4.py` | Lyon: buildings not used for the ranking |
| `roads_C_layout.csv` | Section S10 | `roads5.py` | Lyon: rankings with typical layouts |
| `roads_D_all_windows.csv` | Tables S12 and S14 | `roads7.py` | Lyon: rankings with the same sides counted |
| `roads_summary_lyon.csv` | Table S16 | `roads6.py` | Lyon: effects by ranking and treated length |
| `floor_result_lyon.csv` | Section S3 | `analyse.py` | Lyon: noise at the height of the floor instead of 4 m |
| `speed30_lyon.csv` | Section S12 | `speed30.py` | Lyon: speed scenarios |
| `map_coverage.csv` | Table S22 | `map_coverage.py` | Share of road segments with a value of 50 dB or more on the carriageway in the public map, by daily traffic |
| `without_rennes.csv` | Table S23 | `without_rennes.py` | Main results with and without Rennes |

## Column names

Percentages are in %, temperatures and falls in temperature in °C, noise in dB, lengths in km.

**General**

| Name | Meaning |
|---|---|
| `city` | city; `mean of 6` is the unweighted mean of the six cities; Paris is a reference value and is not in the mean |
| `lo`, `hi` and `*_lo`, `*_hi` | 95% confidence interval, buildings resampled unless noted otherwise |
| `n`, `records` | number of dwelling records; `buildings`, `bldg` number of buildings (or a percentage where the file is about shares) |
| `map` | form of the noise map: 5 dB bands (`band`) or continuous values, Lyon only (`cont`, `continuous`); `cband` continuous values put into bands |
| `cut` | uniform reduction of noise on all façades, dB |
| `all50`, `all55`, `share`, `nq` | share of dwellings whose windows all face sides at 50 dB (55 dB) or more = dwellings without a window on a quiet side |
| `noquiet_bldg_quiet`, `noquiet_bldg_none` | the same, in a building with (without) a side below 50 dB |
| `bon`, `moyen`, `insuffisant` | national summer comfort rating: good, medium, insufficient |

**Room temperature**

| Name | Meaning |
|---|---|
| `group` | `all` = all sampled dwellings, `affected` = dwellings without a window on a quiet side |
| `var` | variant of the calculation; `f0.05` = opening of 5% of 25% of the window outline (main), `f0.13`, `f0.2`, `f1` = larger openings |
| `sc` | `shut` all windows closed, `open` all windows open, `n0` only quiet windows open at baseline, `n5` and `n10` the same after 5 and 10 dB; Lyon only: `h{d}` decided hour by hour, `b{d}` decided at 23:00 and kept until morning, `dawn` all open only from 02:00 to 06:00 (d = size of the reduction) |
| `hw_mean`, `su_mean` | mean nighttime indoor temperature (23:00-07:00) on the 16 heatwave nights, and from June to August |
| `hw_dh28`, `hw_h28` | degree-hours and hours above 28 °C on the heatwave nights |
| `lost`, `lost_noise`, `lost_h` | cooling lost because of noise (°C or degree-hours; `lost_h` hours of cooling opportunity) |
| `gain3`, `gain5`, `gain10` | reduction in indoor temperature with a reduction of 3, 5 and 10 dB |
| `regain5`, `rec5` | fraction of lost cooling recovered with 5 dB |
| `model` | way of opening windows: `step` = only quiet windows opened; `measured_c` = survey-based, with 11.3% of dwellings where windows are always closed; `measured_no_c` = survey-based without this share; `line` = linear change with noise |
| `A`, `B`, `C`, `D` | window state at night: A only quiet windows open; B open-window noise exposure (B1 without, B2 with a window on a quiet side); C closed because of noise; D always closed |
| `BtoA` and similar | dwellings that change from one state to another |

**Assessment by building** (`building_level_*.csv`)

| Name | Meaning |
|---|---|
| `group` | `hidden` = dwellings without a window on a quiet side in buildings with a façade below 50 dB; `no quiet window` = all dwellings without a window on a quiet side; `all` = all sampled dwellings |
| `measure` | `hw_mean`, `hw_h28`, `hw_dh28` as above; `su_usable` night hours from June to August above 26 °C with cooler outdoor air and a window that can be opened; `su_lost26` the same hours without such a window |
| `dwelling` | value when only windows on sides below 50 dB are opened (main calculation) |
| `main`, `one`, `every` | values when window opening is judged by the building: `main` all windows of the `hidden` dwellings are opened; `one` the same with the whole window area on one side (no cross-flow); `every` all dwellings in buildings with a façade below 50 dB open all windows |
| `*_diff` | difference from `dwelling`; for `hw_mean`, minus the overestimate of cooling |
| `*_missed_pct` | share of the lost cooling hours (`su_lost26`) that the building-level assessment does not count, % |
| `gain5_*`, `gain5_*_missed_pct` | benefit of a 5 dB reduction in each assessment, and the share of it that the building-level assessment misses, % |
| `value`, `sampling_*`, `all_*`, `value_night_f005` | overestimate of cooling on heatwave nights, °C: main opening (5%); interval from resampling buildings (and respondents for `survey`); interval that also includes the error of the measured cooling; value from the rooms used for these intervals |
| `n_hidden`, `buildings_hidden`, `hidden_records`, `no_quiet_facade_records`, `hidden_weighted` | sampled `hidden` dwellings and their buildings; share of all records that are `hidden`, and share without a window on a quiet side in buildings with no façade below 50 dB, %; weighted share of `hidden` in the sample, % |

**Roads**

| Name | Meaning |
|---|---|
| `rank` | `uniform` equal-allocation ranking; `allwin` actual-window-area ranking; `regain` quietest-window ranking; `along` roadside-dwelling ranking; `noisy` noisy-roadside ranking (registered dwellings in buildings with a façade orientation at the threshold or more, counted on the nearest segment within 30 m); `band` the same with façade orientations less than 5 dB above the threshold only; `bldg` quietest-building-façade ranking; `loudest` loudest-road ranking; `wall60` dwellings with a façade at 60 dB or more; `heat` weighted by the expected reduction in indoor temperature; `beh` window-opening behavior; `noisyopen` reduction in open-window noise exposure; `balanced` balanced multi-threshold ranking; `multiA` ranking by mean standardized score; `surveyB` window-opening behavior without a threshold; `sum_raw` sum without standardization; `layout` window records replaced by the mean layout; `allwinEq` equal weights for the sides with windows; `uniform_uncal` equal allocation before the adjustment to the noise map; `random` random order; `public` or `all` all public roads |
| `rankT`, `T` | noise threshold for which the ranking was made, and for which the effect is measured |
| `metric` | `regain` dwellings that gain access to a quiet window; `noisy_open` reduction in open-window noise exposure; `cross` increase in dwellings with two opposite quiet sides; `heat_step`, `step_hw_dh28` and `heat_beh`, `beh_hw_dh28` reduction in degree-hours with only quiet windows opened and with survey-based window opening; `open_gain` increase in dwellings where the quietest window is open. `_all_records` = calculated for all records instead of the sample |
| `length_share`, `length` | treated share of the length of public roads |
| `share` | effect relative to a 5 dB reduction along all public roads, % |
| `minus_along`, `minus_allwin` and similar | difference from the ranking named, percentage points |
| `minus_along_double`, `along_double_lo`, `along_double_hi` | in `roads_length_*.csv`: effect of this row minus the effect of the roadside-dwelling ranking with twice the treated length (5% against 10%, 10% against 20%), percentage points, and its 95% confidence interval from resampling the same buildings for both rankings |
| `minus_noisy`, `minus_band`, `noisy_lo`, `noisy_hi` and similar | difference from the noisy-roadside ranking (`noisy`) or from the same ranking with façades less than 5 dB above the threshold (`band`), percentage points, with its 95% confidence interval; `minus_noisy_double`, `minus_band_double`: difference from that ranking with twice the treated length |
| `case` | in `roads_robust_*.csv`: distance that counts as roadside, or the state of the calculation (before or after the adjustment to the noise map) used for the ranking and for the effect |
| `noisy_road`, `margin_noisy` | in `roads_traffic30_toulouse.csv`: effect of the noisy-roadside ranking, and the equal-allocation ranking minus it |
| `dwellings`, `all_roads`, `before` | number of dwellings: effect of the selected roads, effect of all public roads, and dwellings with open-window noise exposure before treatment (registered dwellings in buildings with records) |
