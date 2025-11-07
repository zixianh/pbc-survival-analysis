# PBC Survival Analysis (KM · Log-Rank · Cox)

Minimal survival analysis on the `pbc` dataset (`survival` R package) to evaluate the effect of D-penicillamine and key clinical factors.

## Quick Run
install.packages(c("survival","survminer","tidyverse","MASS"))
source("pbc_survival_km_cox.R")  # runs KM, log-rank, Cox, AIC, risk grouping

## Methods
- Kaplan–Meier survival curves by treatment / sex
- Log-rank tests for group survival differences
- Cox Proportional Hazards model with AIC-based model selection
- Risk stratification based on Cox linear predictor (High vs Low)

## Key Findings
- No significant survival benefit for D-penicillamine (log-rank p > 0.05)
- Bilirubin and disease stage are strong predictors of mortality
- Including sex in the Cox model improves model fit (lower AIC)

## Visualization (PDF Report)
See full survival plots and output here:
[pbc_survival_km_cox.pdf](pbc_survival_km_cox.pdf)

## Files
pbc_survival_km_cox.R        # analysis script
pbc_survival_km_cox.pdf      # compiled survival plots + results
