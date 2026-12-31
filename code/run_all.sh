#!/bin/bash
# Order of the scripts and their arguments. Run from a working folder that contains data/ and work/ (see DATA_SOURCES.md):
#   bash /path/to/code/run_all.sh
# The whole calculation takes many hours; each step can also be run alone. Files that are already there are read again, not made again, by some of the download scripts.
set -e
C=$(cd "$(dirname "$0")" && pwd); O=out; CITIES="lille strasbourg rennes lyon toulouse marseille"; DEPS="59 67 35 69 31 13"
WITHP="$CITIES paris"; DP="$DEPS 75"; DW="$DP 92 94"   # Paris: reference value, and rooms in the comparison with the bedroom measurements (step 4); 92 and 94 for weather stations
mkdir -p work/faces3 data/{bdnb,extraM,ademe,wx,wxh,wxy,wx0405,out,noise,shade,cut,cut13,building,rank,night,hour,years,day13,daytime,wind,road} work/{lyon,toulouse,marseille,rennes} $O/{survey160,wind,roads,floor,eplus,fig}
gcc -O3 -march=native -ffast-math -fopenmp -shared -fPIC $C/rays.c -o work/lyon/rays.so -lm

# 1. Public data (noise maps, roads, building archives and measurements are downloaded by hand, see DATA_SOURCES.md)
python3 $C/bdnb_remote.py data/bdnb $DP; python3 $C/fetch_raw.py data/extraM; python3 $C/fetch_extra.py data/extraM; python3 $C/ademe_comfort.py data/ademe $DP
python3 $C/wx.py data/wx $DW; python3 $C/wxh.py data/wxh $DW; python3 $C/wxh_years.py data/wxy $DEPS; python3 $C/winddir.py data/wind_dd.parquet
python3 $C/paris_hourly.py data/paris_hourly.parquet; python3 $C/hour_profile.py $O

# 2. Façades: direct solar radiation, shadows and nighttime noise
for c in $WITHP; do python3 $C/city_sun.py $c data/bdnb_zip data/out 4; python3 $C/noise_walls.py $c; done
python3 $C/prep.py data/bdnb_zip/d69.zip; python3 $C/calib_src.py data/noise_maps/ln_metro.tif; python3 $C/lyon_facade_noise.py data/noise_maps/ln_metro.tif data/bdnb_zip/d69.zip
for c in $WITHP; do python3 $C/shade.py $c data/bdnb_zip $C data/shade 4; done

# 3. Dwellings without a window on a quiet side
python3 $C/noisy_hot.py; python3 $C/robust_count.py $O
for s in comfort adjust ci city_ci comfort_recalc comfort_noise noise_cut windows checks; do python3 $C/$s.py $O; done

# 4. Bedroom measurements of the national housing survey (CNL1) and the opening of the windows
python3 $C/wx0405.py data/wx0405 $DEPS; D="data/cnl1 data/wx0405"
python3 $C/calibrate_cnl1.py $D $O; python3 $C/traffic_window_cnl1.py $D $O; python3 $C/window_temp_cnl1.py $D $O; python3 $C/validate2_cnl1.py $D $O
python3 $C/join_co2.py; W=work/co2n.parquet; python3 $C/within_home.py $W data/wx0405 $O; python3 $C/occupancy_dose.py work/w81.parquet data/cnl1 $O
python3 $C/widen_cnl1.py $D $O $W; python3 $C/widen_sens.py $W $O; python3 $C/validate4_within.py $D $O $W

# 5. Room temperature (n = number of sampled dwellings before exclusions)
cp $O/hour_profile_paris.csv $O/calibration_cnl1.csv $C/../results/
for c in $CITIES; do n=1300; [ $c = lyon ] && n=2200
  python3 $C/rooms_cut.py $c $n data/cut; python3 $C/rooms_cut.py $c $n data/cut13 f0.13; python3 $C/rooms_rank.py $c $n data/rank hold
  python3 $C/rooms_building.py $c $n data/building
  for f in f0.02 f0.05 f0.1 f0.13 f0.2 f1; do python3 $C/rooms_night.py $c 900 data/night $f; done
  for v in ref nosun light big; do python3 $C/rooms_hour.py $c 700 data/hour $v; done
  python3 $C/rooms_years.py $c $n data/years data/wxy 2019 2020 2021 2022 2023 2024 2025 2026
  python3 $C/rooms_day.py $c 900 data/day13 f0.05 0.13; python3 $C/rooms_day.py $c 900 data/day13 f0.13 0.05; python3 $C/rooms_day.py $c 900 data/day13 f0.13 0.4
  for d in cool closed away camp noise; do python3 $C/rooms_daytime.py $c $n data/daytime f0.05 $d; done
  for v in ref calm half double mean dir; do python3 $C/rooms_wind.py $c 900 data/wind $v > data/wind/${c}_$v.log; done
done
python3 $C/rooms_cut.py lyon 1300 data/cut base; cp data/cut/lyon_base.parquet data/cut13/
for f in f0.02 f0.05 f0.1 f0.2 f1; do python3 $C/rooms_night.py paris 900 data/night $f; done; python3 $C/cooling_by_co2.py
for s in cut_summary behaviour_measured states recovery attributes behaviour_heat behaviour_sens day_opening day_summary opening_uncertainty three_openings; do python3 $C/$s.py $O; done
python3 $C/building_summary.py data/building $O; python3 $C/building_opening.py $O
python3 $C/states_indep.py $O/window_state_changes_independent.csv; python3 $C/wind_summary.py $O/wind; python3 $C/years_summary.py data/years $O
for s in behaviour_measured states; do SURVEY=160 python3 $C/$s.py $O/survey160; done; SURVEY=160 python3 $C/states_indep.py $O/survey160/window_state_changes_independent.csv
python3 $C/uk_model_check.py data/uk17 data/uk21 $O

# 6. Noise by floor, hour of the night, and roads in Lyon
python3 $C/speed30.py $O/floor; python3 $C/analyse.py $O/floor work/lyon/cal250.parquet cal250
python3 $C/hourly_noise.py $O; python3 $C/rooms_hourly.py $O f0.05,base
R=$O/roads; python3 $C/roads.py $R; python3 $C/roads2.py $R data/road; python3 $C/rooms_road.py 2200 data/road; python3 $C/road_rooms_summary.py $R; python3 $C/roads3_f005.py $R work/faces3
for s in roads4 roads5 roads6 roads7 roads8_map; do python3 $C/$s.py $R; done

# 7. Roads in four cities
python3 $C/tls_prep.py; python3 $C/val_prep.py marseille; python3 $C/val_prep.py rennes
python3 $C/roads_city.py lyon cont $R/roads_city_lyon_cont.csv; python3 $C/roads_city.py lyon cband $R/roads_city_lyon_cband.csv; python3 $C/roads_city.py toulouse band $R/roads_city_toulouse_band.csv
for a in "lyon cont" "toulouse band"; do set -- $a; python3 $C/roads_extra.py $1 $2 $R/$1; python3 $C/roads_multi.py $1 $2 $R/$1; done
for a in "lyon cont" "toulouse band" "marseille band" "rennes band"; do set -- $a; python3 $C/roads_val.py $1 $2 $R/roads_val_$1.csv; python3 $C/roads_length.py $1 $2 $R/roads_length_$1.csv; python3 $C/roads_robust.py $1 $2 $R/roads_robust_$1.csv; python3 $C/check_noisy.py $1 $2 50 0.1; done
python3 $C/map_coverage.py $O/map_coverage.csv; python3 $C/without_rennes.py $C/../results $O/without_rennes.csv

# 8. Figures (read ../results; Figs. 1, 5, S2 and S5 also need the building and road data)
Q=$C/../results; F=$O/fig
for k in fig2 figS1 figS3 figS4; do python3 $C/figs_misc_en.py $Q $k $F/$k.png; done; python3 $C/fig3_cooling_en.py $Q $F/fig3.png; python3 $C/fig4_cities_en.py $Q $F/fig4.png; python3 $C/fig5_thresholds_en.py $F
python3 $C/figS5_roads_en.py $R/roads_selected_segments.csv $R/roads_val_lyon_sel.npz $F/figS5.png
# Figs. 1 and S2 show one city block. The center of the block and the building of Fig. 1b are given as arguments:
# python3 $C/block_data.py data/bdnb_zip/d69.zip data/noise_maps/ln_metro.tif CX CY 105 work/block.pkl; python3 $C/lyon_facade_noise.py data/noise_maps/ln_metro.tif data/bdnb_zip/d69.zip work/block.pkl work/block_corr.pkl
# python3 $C/fig1_block_en.py work/block_corr.pkl $R/roads_val_lyon_sel.npz $F/fig1.png BUILDING_ID; python3 $C/figS2_sun_noise_en.py work/block_corr.pkl $F/figS2.png 215 45

# Comparison with EnergyPlus: make_cases.py 30 $O/eplus writes the input files (idf/), the weather file and model_results.csv; run_eplus.py is copied there and run in that folder;
# then recalibrate.py $O/eplus model_nights.csv $O and eplus_within.py $O $O/recalibration_curve.csv. flow_swap.py separates the effect of the ventilation equation.
