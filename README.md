# DR-kink-test

- `functions.R`: Implements DRT, LST, MKQR, and profile least-squares threshold estimation.
- `simulation.R`: Generates simulation data, runs the three tests, summarizes size and power, and draws the power figures.
- `estimation.R`: Runs the threshold-estimation simulations and summarizes bias, standard deviation, and misclassification rate.
- `real_data.R`: Prepares and analyzes the PBC, Taiwan, and ACTG 175 data and produces the tables and figures.
- `kink_boot.c`: Accelerates bootstrap calculations over candidate thresholds.
