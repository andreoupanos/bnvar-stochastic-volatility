#!/usr/bin/env bash
set -euo pipefail
umask 077
pkg=bnvar_simulation_v1
stage=${1:-pilot}; mode=${2:-base}
case "$stage" in pilot) total=34 ;; full) total=850 ;; *) echo "Choose pilot or full"; exit 2 ;; esac
case "$mode" in base|extend) ;; *) echo "Choose base or extend"; exit 2 ;; esac
for file in R/{numerics,volatility_blocks,sampler}.R "$pkg"/{job.sh,design.R,fit.R,report.R}; do
  [[ -s "$file" ]] || { echo "Missing $file. Run from BNVAR_Longleaf_Analysis."; exit 1; }
done
for program in sbatch flock zip; do command -v "$program" >/dev/null || { echo "Missing $program"; exit 1; }; done
out=outputs/sim_network_v1/$stage
mkdir -p "$out/logs"
pre=$(sbatch --parsable --job-name=bnv_pre --time=00:30:00 --output="$out/logs/pre-%j.log" "$pkg/job.sh" smoke)
pre=${pre%%;*}
echo "Sampler preflight: $pre"
fit=$(sbatch --parsable --job-name=bnv_sim --dependency="afterok:$pre" --kill-on-invalid-dep=yes \
       --array="1-$total%8" --output="$out/logs/fit-%A_%a.log" "$pkg/job.sh" fit "$stage" "$mode")
fit=${fit%%;*}
echo "Simulation array: $fit ($total tasks, at most 8 running)"
report=$(sbatch --parsable --job-name=bnv_sum --time=00:30:00 --dependency="afterany:$fit" \
           --output="$out/logs/summary-%j.log" "$pkg/job.sh" report "$stage")
echo "Report job: ${report%%;*}"
echo "Results: $out/simulation_results.zip"
