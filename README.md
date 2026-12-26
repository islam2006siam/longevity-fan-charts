# Longevity fan charts

R code for the paper "Are Longevity Fan Charts Honest? A Multi-Country Audit and Cross-Population Recalibration of Mortality Forecast Intervals".

## Requirements

R 4.3.3 with StMoMo 0.4.1, forecast 9.0.2, data.table 1.18.4, matrixStats 1.2.0, MASS 7.3-60.0.1, digest 0.6.34, ggplot2 3.5.1, patchwork 1.3.0, demography 2.0 and wpp2024 1.1.3.

## Data

The United Nations data are read from the `wpp2024` package.

The Human Mortality Database (www.mortality.org, free registration) is not redistributed here. Download the two releases and unpack them next to the work folder:

- release of 14 December 2026: `hmd_new/Deaths_1x1/` and `hmd_new/Exposures_1x1/`
- release of 20 July 2022: `hmd_2022/deaths/Deaths_1x1/` and `hmd_2022/exposures/Exposures_1x1/`

## Run

Set the two paths at the top of `run_all.sh` and run it. The work folder needs about 12 GB.

## Files

| Block | Files |
|---|---|
| Settings and functions | `config.R`, `lib_fit.R`, `lib_calib.R`, `lib_par.R` |
| Data | `01`, `12`, `13`, `18` |
| Model fitting and simulation | `02`, `03`, `17` |
| Recalibration | `04`, `05` |
| Main results and figures | `06`, `07`, `08`, `11`, `14`, `15`, `16`, `20`, `22`, `31`, `32` |
| Annuity values at the end of 2023 | `09`, `10` |
| Earlier period | `19` |
| Fitting window, cohort process and M7 | `21`, `23` to `30` |
| Parameter uncertainty and annuity values against outcomes | `33` to `37`, `39`, `40` |
| Proposition 1 | `38` |
