# Survival Analysis of the METABRIC Breast Cancer Cohort

This project evaluates relapse-free survival in the METABRIC cohort and
quantifies associations with treatment exposures and tumor characteristics using
standard clinical survival methods.

## Objective

Determine whether clinical variables (treatments, tumor size/stage, age at
diagnosis) are associated with relapse-free survival.

## Data

Source: METABRIC breast cancer dataset (CSV). The analysis focuses on
relapse-free status, time to relapse (months), chemotherapy, hormone therapy,
radiotherapy, tumor size, tumor stage, and age at diagnosis.

## Methods

- Data cleaning: remove records with missing relapse status/time or treatment indicators.
- Kaplan-Meier estimator for relapse-free survival curves.
- Log-rank tests to compare survival distributions between treatment groups.
- Cox proportional hazards model for covariate-adjusted hazard ratios.
- Schoenfeld residuals to assess proportional hazards assumptions.

## Key Outputs

- Kaplan-Meier plots with confidence intervals and risk tables.
- Log-rank p-values for treatment comparisons.
- Cox model summary and forest plot for clinical covariates.
- Reproducibility details via `sessionInfo()` at the end of the report.

## Project Structure

- data/raw: raw dataset
- data/processed: cleaned or derived datasets
- R: setup utilities
- reports: analysis report (R Markdown and rendered Markdown)
- results/figures: exported plots
- results/tables: exported tables
- docs: notes and write-ups

## Requirements

- R 
- Packages: tidyverse, survival, ggsurvfit, survminer

## Setup

Run once to install required packages:

```r
source("R/setup.R")
```

## Run

From the repository root:

```r
rmarkdown::render("reports/Survival_Analysis.Rmd")
```

## Notes

The report reads the dataset from `data/raw/breast_cancer_metabric.csv`.
The rendered report is available at `reports/Survival_Analysis.md`.
