# Socioeconomic Inequality in Foodborne Diarrheal Mortality and Incidence (2000–2021)

This repository contains the reproducible `R` analysis script for evaluating cross-national socioeconomic inequality (concentration index, bootstrap 95% confidence intervals, 2021 Wagstaff decomposition, balanced/unbalanced country sensitivity analyses, population-weighted sensitivity analyses, and log-GNI / log-outcome / GLM sensitivity models) in foodborne diarrheal disease incidence and mortality from 2000 to 2021.

## Repository Structure
- `scripts/analysis.R`: End-to-end R script for data preparation, concentration index estimation, Wagstaff decomposition with HC3 standard errors and influence diagnostics, balanced-country trend analyses, pathogen-specific regional comparisons, population-weighted sensitivity models, and log-GNI / log-outcome / GLM sensitivity analyses.

## Data Requirements
Place the input dataset (`data.xlsx`) in the working directory before running `scripts/analysis.R`. Required columns include `country_code`, `country_name`, `year`, `gni_per_capita`, `who_region`, `population`, `population_5_years`, relevant outcome rate columns, and 2021 decomposition covariates.

## R Dependencies
`readxl`, `dplyr`, `tidyr`, `stringr`, `ggplot2`, `janitor`, `purrr`, `scales`, `forcats`, `lmtest`, `sandwich`, `car`, `writexl`, `zoo`.