"""Recreate the two Section 5 tables from the archived simulation results."""
import csv
from math import sqrt
from pathlib import Path
from statistics import mean, stdev

ROOT = Path(__file__).resolve().parent


def read_rows(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def fixed_design_table():
    rows = read_rows(ROOT / "theory" / "fixed_design.csv")
    risks = {(r["signal"], r["method"]): float(r["exact_risk"]) for r in rows}
    print("Fixed-design prediction risk")
    print(f"{'Coefficient pattern':24} {'Graph':>9} {'Unit ridge':>12} {'Matched ridge':>15}")
    for signal, label in [("constant", "Identical"), ("smooth", "Smooth around the cycle"),
                          ("unstructured", "Unstructured"), ("alternating", "Alternating signs")]:
        values = [risks[signal, method] for method in ("graph", "ridge_floor", "ridge_matched")]
        print(f"{label:24} {values[0]:9.2f} {values[1]:12.2f} {values[2]:15.2f}")


def paired_interval(rows, regime, model, metric):
    def losses(method):
        selected = [r for r in rows if r["regime"] == regime and r["model"] == method]
        if len(selected) != 50 or {int(r["rep"]) for r in selected} != set(range(1, 51)):
            raise ValueError(f"Expected 50 distinct replications for {regime}, {method}")
        return {(int(r["rep"]), int(r["seed"])): float(r[metric]) for r in selected}

    fitted, ridge = losses(model), losses("ridge")
    if fitted.keys() != ridge.keys():
        raise ValueError(f"Replication or seed mismatch for {regime}, {model}")
    differences = [value - ridge[key] for key, value in fitted.items()]
    center = mean(differences)
    # The 97.5th percentile of Student's t with 49 degrees of freedom.
    margin = 2.009575237129 * stdev(differences) / sqrt(50)
    return f"{center:.4f} [{center - margin:.4f}, {center + margin:.4f}]"


def forecast_table():
    rows = read_rows(ROOT / "reference" / "replicate_losses.csv")
    print("\nOne-step forecast loss relative to matched ridge (95% Monte Carlo intervals)")
    print(f"{'Graph structure':26} {'Coefficient-only: mean loss':30} Volatility-only: covariance loss")
    for regime, label in [("neither", "Neither component"), ("B_signal", "Lag coefficients only"),
                          ("h_signal", "Volatility increments only"), ("both", "Both components")]:
        location = paired_interval(rows, regime, "B_only", "mean_loss")
        covariance = paired_interval(rows, regime, "h_only", "cov_loss")
        print(f"{label:26} {location:30} {covariance}")


if __name__ == "__main__":
    fixed_design_table()
    forecast_table()
