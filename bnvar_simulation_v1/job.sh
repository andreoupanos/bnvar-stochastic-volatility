#!/usr/bin/env bash
#SBATCH --partition=econ
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=12:00:00
set -eo pipefail
module add r/4.5.0
set -u
umask 077
cd "${SLURM_SUBMIT_DIR:?Submit from the BNVAR project root}"
export R_LIBS="$HOME/R/longleaf-4.5${R_LIBS:+:$R_LIBS}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
pkg=bnvar_simulation_v1
case "$1" in
  smoke) Rscript --vanilla "$pkg/fit.R" smoke ;;
  fit) stage=$2; mode=$3; id=${SLURM_ARRAY_TASK_ID:?Missing task ID}
       flock "outputs/sim_network_v1/$stage/task-$id.lock" Rscript --vanilla "$pkg/fit.R" "$stage" "$id" "$mode" ;;
  report) Rscript --vanilla "$pkg/report.R" "$2" ;;
  *) exit 2 ;;
esac
