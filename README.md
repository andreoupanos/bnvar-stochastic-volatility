# Replication code for Network Priors for Bayesian Vector Autoregressions with Stochastic Volatility

## Quick start

To reproduce the tables and the ordering comparison from the archived results, download and extract the [repository ZIP](https://github.com/andreoupanos/bnvar-stochastic-volatility/archive/refs/heads/master.zip). Open a terminal in the folder containing this README, `table.py` and `ordering.py`. The three commands below require only Python 3.8 or later. They do not refit the models.

**Windows (PowerShell)**

```powershell
py -3 bnvar_simulation_v1/tables.py
py -3 table.py
py -3 ordering.py
```

**macOS or Linux**

```bash
python3 bnvar_simulation_v1/tables.py
python3 table.py
python3 ordering.py
```

The first command prints Tables 1 and 2 (Section 5), the second prints Table 3 (Section 6), and the third reports how the payroll forecasts change when we reorder the states. As a check, the mean gain of network SV over matched diagonal SV in Table 3 should be 0.0129 per state.

## Fixed-design calculations in Sections 3 and 5

Run `python3 check_cycle_risk.py` (Windows: `py -3 check_cycle_risk.py`) from the repository root. This script requires Python 3 and NumPy.

For Section 3, the script computes the variance saving relative to unit-precision ridge, the sufficient threshold for lower prediction risk, and the graph energy of the four coefficient patterns in Table 1. For Section 5, it compares prediction risks for cycle graphs with 6, 12 and 24 nodes under identical and alternating coefficient rows. It reports risk ratios against both ridge benchmarks and decomposes the comparison with unit-precision ridge into additional squared bias and variance saved per equation.

These calculations are deterministic and require no model fitting or external data.

## Section 5. Simulations

The first table uses the archived fixed-design risks. For the second, the script pairs the losses from each simulation replication and computes the mean differences and Monte Carlo intervals. The [simulation instructions](bnvar_simulation_v1/README.md) explain how to repeat the fixed-design calculations locally with NumPy and how to run the full VAR experiment on Longleaf using Slurm.

## Section 6. Real-time forecasts of Midwest payroll growth

This application forecasts the next BLS payroll release for twelve states at each of twelve forecast origins in 2023. It compares network, independent and matched diagonal stochastic volatility (SV) with a constant-covariance VAR. The score is the joint predictive log density per state. Higher values indicate greater density at the released outcome.

### Table 3

The script `table.py` reads the 48 archived Longleaf scores in `reference/scores_2023.csv` and reports the four means, paired gains, win counts and the comparison excluding December.

### Sensitivity to state ordering

The script `ordering.py` checks that all 36 original-order SV scores agree with the archived scores used for Table 3. It then compares [180 archived fits](reference/payroll_fit_diagnostics.csv) covering five orderings, three SV models and twelve forecast months. The [state lists](reference/payroll_orders.csv) give the original order, its reverse, and three random permutations fixed before refitting. The shuffles were generated with three successive calls to `rng.sample(states, 12)` from the paper order using Python's `rng = random.Random(20231208)`.

Gain, Ex-Dec and Wins compare network SV with matched diagonal SV. Gain is the average monthly difference in joint log score per state. Ex-Dec omits December. Wins counts months with a positive difference. The five mean gains in file order are 0.0129, 0.0318, 0.0496, 0.0297 and 0.0297. The constant covariance column uses the archived benchmark. All nine flagged SV fits remain in the comparison. The archived mcse column estimates each score's Monte Carlo standard error from the variation in average predictive densities across four chains using the delta method.

Each ordering is held fixed across the twelve months and three SV models. The fitting script uses state labels to align training columns, lagged predictors, scales, released outcomes and both axes of the border graph. Month, model and chain seeds are reused across orderings. Each ordering uses the same twelve forecast outcomes.

## Refit the payroll models from the employment data

Use Python 3.8+ (standard library), R and the R package `posterior`. Install the package in R with `install.packages("posterior")` if needed. Longleaf used R 4.5.0. January spot checks also ran under Windows R 4.2.2 with posterior 1.3.1.

### Table 3 (48 fits)

In a fresh copy, run `python3 reproduce.py` (Windows: `py -3 reproduce.py`). On Windows, if Rscript is outside PATH, supply its location, for example:

~~~powershell
py -3 reproduce.py --rscript "C:\Program Files\R\R-4.2.2\bin\Rscript.exe"
~~~

The driver builds the twelve input panels, fits the four models separately for each month, then prints the table from the new scores and the largest absolute difference from the archive. Fits run sequentially with one BLAS thread. Each uses four chains of 24,000 iterations. The individual fits are independent and can also be scheduled separately. Execution can take many hours. The driver prints the month and model before each fit.

### Ordering comparison (180 SV fits)

Run `python3 ordering.py --smoke` for 15 short January tests or `python3 ordering.py --refit` for all 180 fits. On Windows replace `python3` with `py -3` and supply `--rscript` as illustrated above if needed. The full run can take many hours. It runs sequentially and compares fresh scores with the archive. Run the same command after an interruption to reuse completed fits in `work/ordering/`. Start from a fresh copy if the code, data, order definitions or software environment change.

### Read or run the individual steps for Table 3

Run these commands from the same folder as the quick start. On Windows, replace `python3` with `py -3`.

- **Inputs.** `python3 bnvar_payroll_2023/prepare.py all work/inputs` reconstructs each training panel from twelve state-specific ALFRED CSV snapshots for that forecast origin (144 small source files in total). The BLS employment levels and dated release URLs are in `bnvar_payroll_2023/bls_table3.csv`. The output for each month includes the origin date, release date, realized growth, vintage URL and source checksum for every state.
- **Model.** `bnvar_payroll_2023/fit.R` constructs the design and border graph, sets the priors and chain seeds, calls the shared sampler in `R/`, and scores the forecast. `bnvar_payroll_2023/integrate.R` implements numerical integration for SV forecasts. The public model names correspond to network_h (network SV), diagonal_h (matched diagonal SV), ridge_SV (independent SV) and constant (constant covariance). The file `bnvar_payroll_2023/engine.md5` records the checksums of the three original R scripts. The copies in `R/` have updated comments and parse to the same R expressions as the originals.
- **Single fit.** After preparing the data, create `work/parts`, set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS and MKL_NUM_THREADS to 1, then run `Rscript --vanilla bnvar_payroll_2023/fit.R work 2023-01 network_h` from this directory. Each fit writes a score and diagnostic CSV in `work/parts` and chain scores in `work/chain_scores`.
- **Table from fresh fits.** Once all 48 fits are present, run `python3 table.py --refit`. Per-fit review flags are retained. The archived October matched diagonal fit was flagged because a draw accounted for 5.88% of the density. All twelve months enter the comparison.

January Windows spot checks gave a network-minus-matched-diagonal gain of -0.011890, compared with -0.012510 on Longleaf. The archived scores reproduce the displayed table to its reported precision. Fresh MCMC estimates can differ across computing environments.
