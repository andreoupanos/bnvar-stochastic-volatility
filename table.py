"""Summarize twelve paired payroll forecasts per model. Python standard library."""
import csv
import math
import sys
from pathlib import Path
from statistics import mean

ROOT = Path(__file__).resolve().parent
MODELS = {"network_h": "Network SV", "ridge_SV": "Independent SV",
          "diagonal_h": "Matched diagonal SV", "constant": "Constant covariance"}
MONTHS = [f"2023-{month:02d}" for month in range(1, 13)]
expected = {(month, model) for month in MONTHS for model in MODELS}

def load_scores(files):
    scores = {}
    for path in files:
        with path.open(newline="") as stream:
            for row in csv.DictReader(stream):
                key = row["target"], row["model"]
                score = float(row["score"])
                if key in scores or not math.isfinite(score):
                    raise ValueError(f"Duplicate or invalid score: {key}")
                scores[key] = score
    if scores.keys() != expected:
        raise ValueError(f"Check missing or unexpected fits: {scores.keys() ^ expected}")
    return scores

reference = load_scores([ROOT / "reference" / "scores_2023.csv"])
scores = reference
if sys.argv[1:]:
    if sys.argv[1:] != ["--refit"]:
        raise SystemExit("Usage: table.py [--refit]")
    scores = load_scores(sorted((ROOT / "work" / "parts").glob("*.csv")))
    print("Maximum absolute monthly difference from Longleaf:",
          max(abs(scores[k] - reference[k]) for k in expected))
print(f"{'Specification':22} {'Mean':>8} {'Gain':>8} {'Wins':>6}")
for model, label in MODELS.items():
    values = [scores[month, model] for month in MONTHS]
    gains = [scores[month, "network_h"] - scores[month, model] for month in MONTHS]
    gain = "---" if model == "network_h" else f"{mean(gains):.4f}"
    wins = "---" if model == "network_h" else f"{sum(x > 0 for x in gains)}/12"
    print(f"{label:22} {mean(values):8.4f} {gain:>8} {wins:>6}")
    if model == "diagonal_h":
        without_december = mean(gains[:-1])
print(f"Network minus matched diagonal, excluding December: {without_december:.4f}")
