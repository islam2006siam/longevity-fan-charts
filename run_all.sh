#!/bin/sh
set -e

export LFC_ROOT="/path/to/longevity-fan-charts"
export LFC_WORK="/path/to/work"
export LFC_CODE="$LFC_ROOT/R"

A="$LFC_WORK/art"
mkdir -p "$LFC_WORK" "$LFC_ROOT/data" "$LFC_ROOT/results" "$LFC_ROOT/figures"
cd "$LFC_ROOT"

Rscript R/01_data.R
Rscript R/02_check_simulator.R
Rscript R/04_test_calibration.R

Rscript R/03_fit.R main wpp,hmd LC,APC,RH,PLAT,CBD,M7 50 89 6
Rscript R/03_fit.R age30 wpp LC,APC,PLAT 30 89 6
Rscript R/03_fit.R age95 wpp LC,APC,CBD 50 95 6
Rscript R/03_fit.R vint hmd2022 LC,APC,CBD 50 89 6

Rscript R/05_calibrate.R main wpp 3
Rscript R/05_calibrate.R main hmd 3
Rscript R/05_calibrate.R age30 wpp 3
Rscript R/05_calibrate.R age95 wpp 3
Rscript R/05_calibrate.R vint hmd2022 3

Rscript R/06_analyse.R main
Rscript R/07_followup.R
Rscript R/08_by_sex.R
Rscript R/09_pricing.R
Rscript R/10_pricing_alt.R
Rscript R/11_extra.R
Rscript R/12_vintage.R
Rscript R/13_old_vintages.R
Rscript R/14_figures.R
Rscript R/15_supplementary.R
Rscript R/16_ages_vintage.R ages
Rscript R/16_ages_vintage.R vint
Rscript R/17_check_m7.R

Rscript R/18_early_data.R data
Rscript R/03_fit.R early hist LC,APC,RH,PLAT,CBD,M7 50 89 6
Rscript R/05_calibrate.R early hist 3
Rscript R/18_early_data.R nowar
Rscript R/05_calibrate.R nowar hist 3
Rscript R/19_early_analysis.R

Rscript R/20_popweighted.R

LFC_WINDOW=25 Rscript R/03_fit.R win wpp,hmd LC,APC,CBD 50 89 6
Rscript R/05_calibrate.R win wpp 3
Rscript R/05_calibrate.R win hmd 3
Rscript R/21_window.R

Rscript R/22_model_horizons.R

LFC_COHORT=stmomo Rscript R/02_check_simulator.R
LFC_COHORT=stmomo Rscript R/03_fit.R coh wpp,hmd PLAT,M7 50 89 6
LFC_COHORT=stmomo Rscript R/03_fit.R cohearly hist PLAT,M7 50 89 6
Rscript R/03_fit.R mc110 wpp,hmd PLAT,M7 50 89 6 "c(1994,2001,2008)"
Rscript R/23_cohort_archive.R coh wpp main "$A"
Rscript R/23_cohort_archive.R coh hmd main "$A"
Rscript R/23_cohort_archive.R cohearly hist early "$A" cohnowar
Rscript R/05_calibrate.R coh wpp 3
Rscript R/05_calibrate.R coh hmd 3
Rscript R/05_calibrate.R cohearly hist 3
Rscript R/05_calibrate.R cohnowar hist 3
Rscript R/24_cohort_compare.R "$A"
Rscript R/25_cohort_noise.R "$A"
Rscript R/26_cohort_process.R 6
LFC_COHORT=stmomo Rscript R/27_cohort_check_m7.R coh "$A"
Rscript R/28_cohort_fitted_projected.R "$A"
Rscript R/29_cohort_failures.R 6

Rscript R/30_m7_cohort_slope.R 6
Rscript R/31_shared_countries.R
Rscript R/32_coverage_summaries.R

export LFC_SAVED="$A"
export LFC_PATHS="$LFC_WORK/par"
mkdir -p "$LFC_PATHS"

Rscript R/34_par_check.R
Rscript R/33_par_fit.R hash main wpp "$A/archive_main_wpp.rds"
Rscript R/33_par_fit.R hash main hmd "$A/archive_main_hmd.rds"
Rscript R/33_par_fit.R hash early hist "$A/archive_early_hist.rds"
Rscript R/33_par_fit.R fit main wpp,hmd 6
Rscript R/33_par_fit.R fit early hist 6

Rscript R/35_par_calibrate.R archive main wpp
Rscript R/35_par_calibrate.R tune main wpp 3
Rscript R/35_par_calibrate.R archive main hmd
Rscript R/35_par_calibrate.R tune main hmd 3
Rscript R/35_par_calibrate.R archive early hist
Rscript R/35_par_calibrate.R tune early hist 3
Rscript R/35_par_calibrate.R summary

Rscript R/36_annuity_backtest.R run wpp 3
Rscript R/36_annuity_backtest.R run hmd 3
Rscript R/36_annuity_backtest.R summary
Rscript R/37_annuity_tail_ranges.R

Rscript R/38_proposition.R
Rscript R/39_blend_by_model.R
Rscript R/40_start_noise.R
