# Replication code for Network Priors for Bayesian Vector Autoregressions with Stochastic Volatility

## Section 5 simulation tables

From the repository root, run `python3 bnvar_simulation_v1/tables.py` (Windows: `py -3 bnvar_simulation_v1/tables.py`). This prints both Section 5 tables using the archived fixed-design risks and the losses for each simulation replication. To rerun the experiments, see the [simulation instructions](bnvar_simulation_v1/README.md).

## Real-time forecasts of Midwest payroll growth

This application forecasts the next BLS payroll release for twelve states at each of twelve forecast origins in 2023. It compares network, independent and matched diagonal stochastic volatility (SV) with a constant-covariance VAR. The score is the joint predictive log density per state. Higher values indicate greater density at the released outcome.

### Recreate the published table from saved scores

From this directory, run `python table.py` (Windows: `py -3 table.py`). This reads the 48 archived Longleaf scores in `reference/scores_2023.csv` and reports the four means, paired gains, win counts and the comparison excluding December.

### Refit from the employment data

Use Python 3.8+ (standard library), R and the R package `posterior`. Install the package in R with `install.packages("posterior")` if needed. Longleaf used R 4.5.0. January spot checks also ran under Windows R 4.2.2 with posterior 1.3.1.

In a fresh copy, run `python reproduce.py`. On Windows, if Rscript is outside PATH, supply its location, for example:

~~~powershell
py -3 reproduce.py --rscript "C:\Program Files\R\R-4.2.2\bin\Rscript.exe"
~~~

The driver builds the twelve input panels, fits the four models separately for each month, then prints the table from the new scores and the largest absolute difference from the archive. Fits run sequentially with one BLAS thread. Each uses four chains of 24,000 iterations. The individual fits are independent and can also be scheduled separately. Execution can take many hours. The driver prints the month and model before each fit.

### Read or run the individual steps

- **Inputs.** `python bnvar_payroll_2023/prepare.py all work/inputs` reconstructs each training panel from twelve state-specific ALFRED CSV snapshots for that forecast origin (144 small source files in total). The BLS employment levels and dated release URLs are in `bnvar_payroll_2023/bls_table3.csv`. The output for each month includes the origin date, release date, realized growth, vintage URL and source checksum for every state.
- **Model.** `bnvar_payroll_2023/fit.R` constructs the design and border graph, sets the priors and chain seeds, calls the shared sampler in `R/`, and scores the forecast. `bnvar_payroll_2023/integrate.R` implements numerical integration for SV forecasts. The public model names correspond to network_h (network SV), diagonal_h (matched diagonal SV), ridge_SV (independent SV) and constant (constant covariance). The file `bnvar_payroll_2023/engine.md5` records the checksums of the three original R scripts. The copies in `R/` have updated comments and parse to the same R expressions as the originals.
- **Single fit.** After preparing the data, create `work/parts`, set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS and MKL_NUM_THREADS to 1, then run `Rscript --vanilla bnvar_payroll_2023/fit.R work 2023-01 network_h` from this directory. Each fit writes a score and diagnostic CSV in `work/parts` and chain scores in `work/chain_scores`.
- **Table from fresh fits.** Once all 48 fits are present, run `python table.py --refit`. Per-fit review flags are retained. The archived October matched diagonal fit was flagged because a draw accounted for 5.88% of the density. All twelve months enter the comparison.

January Windows spot checks gave a network-minus-matched-diagonal gain of -0.011890, compared with -0.012510 on Longleaf. The archived scores reproduce the displayed table to its reported precision. Fresh MCMC estimates can differ across computing environments.
