"""Fit all 48 calendar-year specifications, then report the fresh scores."""
import argparse
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
APPLICATION = ROOT / "bnvar_payroll_2023"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rscript", default="Rscript", help="Path to Rscript")
    args = parser.parse_args()
    env = os.environ.copy()
    for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        env[variable] = "1"

    def run(command):
        subprocess.run(command, cwd=ROOT, env=env, check=True)

    run([args.rscript, "--vanilla", "-e", "stopifnot(requireNamespace('posterior', quietly=TRUE))"])
    parts = ROOT / "work" / "parts"
    if parts.exists() and any(parts.iterdir()):
        parser.exit(1, "Existing fit outputs in work/parts. Extract a fresh copy for a full rerun.\n")
    parts.mkdir(parents=True, exist_ok=True)
    run([sys.executable, APPLICATION / "prepare.py", "all", "work/inputs"])
    for month in range(1, 13):
        target = f"2023-{month:02d}"
        for model in ("ridge_SV", "network_h", "diagonal_h", "constant"):
            print(f"Fitting {target} {model}", flush=True)
            run([args.rscript, "--vanilla", APPLICATION / "fit.R", "work", target, model])
    run([sys.executable, ROOT / "table.py", "--refit"])


if __name__ == "__main__":
    main()
