# Section 5 simulations

Run the commands below from the repository root, which contains both `R/` and `bnvar_simulation_v1/`.

## Reproduce the two tables

With Python 3.8 or later, run:

    python3 bnvar_simulation_v1/tables.py

On Windows, use `py -3 bnvar_simulation_v1/tables.py`. The table command uses only the Python standard library.

The first table reads the exact prediction risks in `theory/fixed_design.csv`. The second reads `reference/replicate_losses.csv`, pairs models by regime, replication and seed, and calculates the mean difference from ridge and its pointwise 95% t interval across 50 datasets. All available pairs enter the table. The original Longleaf summary is in `reference/paired_summary.csv`. The other reference files record fit status, flagged parameters, and the original run settings and software versions.

## Repeat the calculations from scratch

1. **Fixed-design experiment.** Install NumPy and run `python3 bnvar_simulation_v1/theory/fixed_design.py`. This replaces the CSV next to the script with the recomputed exact risks and their Monte Carlo cross-check.
2. **VAR experiment on Longleaf.** Use a fresh checkout. The launcher expects the econ Slurm partition, the r/4.5.0 module, the R package posterior (the archived run used 1.6.1), and the commands sbatch, flock, and zip. The shared sampler is in the repository's top-level R directory. The fitted models use simulated data.
3. Run `bash bnvar_simulation_v1/submit.sh pilot` for two replications per regime. The launcher runs a short sampler check, schedules fits, and submits a report job. Inspect the pilot results before starting production.
4. Run `bash bnvar_simulation_v1/submit.sh full` for 50 replications per regime. Once the full report finishes, run `bash bnvar_simulation_v1/submit.sh full extend` to extend flagged fits once and regenerate the report. The resulting archive is `outputs/sim_network_v1/full/simulation_results.zip`. Its paired_summary.csv contains the freshly estimated differences and intervals. The distributed table command reads the archived reference results.

Each run records checksums of the simulation scripts and shared sampler. The original Longleaf checksums in `reference/run_info.txt` identify the files used for the archived results. The distributed scripts include editorial comment changes. Start new fits in a fresh output directory so checkpoints and code versions match.

The four main models are fitted to each of 200 datasets. A fifth model using permuted node labels is fitted to the 50 datasets with both signals, for 850 fits altogether. The original full report recorded 832 passes and 18 fits flagged for review. Fresh simulations can differ across software environments.
