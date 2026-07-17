# Doubly Robust Kink Test with Treatment Effect Heterogeneity

This repository contains the R code for the paper:

**A Doubly Robust Test in Kink Regression Models with Treatment Effect Heterogeneity**

## Files

- `functions.R`: Main functions for the proposed doubly robust score test and the least-squares test.
- `sim.R`: Simulation code for evaluating Type I error and power.
- `plot.R`: Code for generating simulation figures from the saved simulation results.
- `real_data.R`: Code for the real data analyses using the PBC and ACTG 175 datasets.

## R packages

The code uses the following R packages:

```r
survival
speff2trial
dplyr
ggplot2
tableone