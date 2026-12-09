"""Section 6. Reconstruct the state-order comparison or rerun the 180 SV fits."""
import argparse
import csv
import math
import os
import subprocess
import sys
from itertools import product
from pathlib import Path
from statistics import mean

ROOT = Path(__file__).resolve().parent
REFERENCE = ROOT / "reference"
APP = ROOT / "bnvar_payroll_2023"
WORK = ROOT / "work" / "ordering"
MONTHS = [f"2023-{i:02d}" for i in range(1, 13)]
MODELS = ("network_h", "ridge_SV", "diagonal_h")


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def load_orders():
    records = read_csv(REFERENCE / "payroll_orders.csv")
    orders = {r["order"]: r["states"].split() for r in records}
    expected = ["paper", "reverse", "shuffle1", "shuffle2", "shuffle3"]
    if list(orders) != expected or len(records) != len(expected):
        raise ValueError("Check the five order labels")
    if len(set(map(tuple, orders.values()))) != 5 or orders["reverse"] != orders["paper"][::-1]:
        raise ValueError("Check the five orderings")
    return orders


def refit(orders, rscript, smoke):
    env = os.environ.copy()
    for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        env[name] = "1"

    def run(*cmd):
        subprocess.run(cmd, check=True, cwd=ROOT, env=env)

    if not smoke:
        run(rscript, "--vanilla", "-e", "stopifnot(requireNamespace('posterior', quietly=TRUE))")
    for order in orders:
        folder = ROOT / "work" / "ordering_smoke" / order if smoke else WORK / order
        parts = folder / "parts"
        parts.mkdir(parents=True, exist_ok=True)
        run(sys.executable, APP / "prepare.py", "all", folder / "inputs")
        for month, model in product(MONTHS[:1] if smoke else MONTHS, MODELS):
            if not smoke and (parts / f"{month}_{model}.csv").exists():
                continue
            print(order, month, model, flush=True)
            run(rscript, "--vanilla", APP / "fit.R", folder, month, model,
                "test" if smoke else "full", order)


def fresh_rows(orders):
    for order, month, model in product(orders, MONTHS, MODELS):
        path = WORK / order / "parts" / f"{month}_{model}.csv"
        row, = read_csv(path)
        if (row["target"], row["model"]) != (month, model):
            raise ValueError(f"Unexpected fit in {path}")
        yield dict(row, order=order)


def load_fits(rows, expected):
    fits = {}
    for row in rows:
        key = row["order"], row["target"], row["model"]
        score = float(row["score"])
        if key in fits or not math.isfinite(score) or row["review"] not in ("TRUE", "FALSE"):
            raise ValueError(f"Invalid fit {key}")
        fits[key] = (score, row["review"] == "TRUE")
    if fits.keys() != expected:
        raise ValueError(f"Missing or unexpected fits: {fits.keys() ^ expected}")
    return fits


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--refit", action="store_true", help="Run or resume all 180 fits")
    mode.add_argument("--smoke", action="store_true", help="Short January test for each order and SV model")
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    orders = load_orders()
    expected = set(product(orders, MONTHS, MODELS))
    saved = load_fits(read_csv(REFERENCE / "payroll_fit_diagnostics.csv"), expected)
    baseline = read_csv(REFERENCE / "scores_2023.csv")
    scores = {(r["target"], r["model"]): float(r["score"]) for r in baseline}
    if len(baseline) != 48 or scores.keys() != set(product(MONTHS, (*MODELS, "constant"))):
        raise ValueError("Check archived payroll scores")
    for month, model in product(MONTHS, MODELS):
        if saved["paper", month, model][0] != scores[month, model]:
            raise ValueError(f"Archived paper-order discrepancy for {month} {model}")
    fits = saved
    if args.refit or args.smoke:
        refit(orders, args.rscript, args.smoke)
        if args.smoke:
            print("January smoke tests passed.")
            return
        fits = load_fits(fresh_rows(orders), expected)
        print("Maximum absolute score difference from archive:",
              max(abs(fits[k][0] - saved[k][0]) for k in expected))
    print("Mean joint log scores per state. Constant covariance uses archived scores.")
    print("Order      Network  Indep.   Matched  Constant  Gain     Ex-Dec   Wins   Flagged fits")
    for order in orders:
        values = [[fits[order, month, model][0] for month in MONTHS] for model in MODELS]
        gains = [n - d for n, d in zip(values[0], values[2])]
        means = [mean(series) for series in values]
        means.append(mean(scores[m, "constant"] for m in MONTHS))
        flags = sum(fits[order, m, model][1] for m, model in product(MONTHS, MODELS))
        numbers = " ".join(f"{v:8.4f}" for v in [*means, mean(gains), mean(gains[:-1])])
        print(f"{order:9} {numbers} {sum(g > 0 for g in gains):3}/12 {flags:5}/36")


if __name__ == "__main__":
    main()
