"""Section 3 illustration. Python 3 + NumPy. Writes the CSV next to this script."""
from pathlib import Path
import csv
import numpy as np

# The fixed-design table reports exact prediction risks for four coefficient patterns.
# For each pattern and prior, we check the exact risk against the average loss over 4,096 simulated datasets.
def run():
    rng = np.random.default_rng(231121)
    d = q = 12
    T = 48
    reps = 4096
    tau0, tau_g = 1.0, 8.0
    grid = np.arange(d)
    adj = np.zeros((d, d))
    adj[grid, (grid + 1) % d] = 1
    adj += adj.T.copy()
    lap = np.diag(adj.sum(axis=1)) - adj
    lam, U = np.linalg.eigh(lap)
    lam = np.maximum(lam, 0)
    a = np.linspace(0.2 * T, 1.8 * T, q)
    Q, _ = np.linalg.qr(rng.standard_normal((T, q)))
    X = Q * np.sqrt(a)
    np.testing.assert_allclose(X.T @ X, np.diag(a), atol=1e-12)
    # choose the matched ridge precision so its prior variance equals the average marginal variance under the graph prior
    graph = tau0 + tau_g * lam
    matched = d / np.sum(1 / graph)
    method_precision = {"graph": graph, "ridge_floor": np.full(d, tau0),
                        "ridge_matched": np.full(d, matched)}
    raw = rng.standard_normal((d, q))
    signals = {"constant": np.tile(raw[:1], (d, 1)),
               "smooth": (np.cos(2*np.pi*grid/d)[:, None] * raw[0] +
                          np.sin(2*np.pi*grid/d)[:, None] * raw[1]),
               "unstructured": raw,
               "alternating": (-1.0)**grid[:, None] * raw[0]}
    rows = []
    for name, initial in signals.items():
        # give all four coefficient patterns the same Frobenius norm so only their arrangement across nodes varies
        B = 3 * initial / np.linalg.norm(initial)
        theta = U.T @ B
        for method, p in method_precision.items():
            # in the graph eigenbasis, each shrinkage factor determines one contribution to squared bias and variance
            s = a[None, :] / (a[None, :] + p[:, None])
            bias = np.sum(a[None, :] * (1-s)**2 * theta**2)
            variance = np.sum(s*s)
            rows.append(dict(signal=name, method=method, squared_bias=bias, variance=variance,
                             exact_risk=bias+variance, graph_energy=np.sum(B*(lap @ B))))
        # Independent check: construct actual response matrices and solve the
        # posterior normal equations by regressor in the original node coordinates.
        sums = {key: [] for key in method_precision}
        precision = {"graph": tau0*np.eye(d) + tau_g*lap,
                     "ridge_floor": tau0*np.eye(d), "ridge_matched": matched*np.eye(d)}
        inverses = {k: np.linalg.inv(a[:, None, None]*np.eye(d) + mat)
                    for k, mat in precision.items()}
        for _ in range(reps // 64):
            y = X @ B.T + rng.standard_normal((64, T, d))
            rhs = X.T @ y
            for method, inv in inverses.items():
                estimated = np.einsum("kij,bkj->bki", inv, rhs)
                sums[method].extend(np.sum((X @ (estimated-B.T))**2, axis=(1, 2)))
        for row in rows[-len(method_precision):]:
            losses = sums[row["method"]]
            row["simulated_risk"] = np.mean(losses)
            row["simulation_se"] = np.std(losses, ddof=1) / np.sqrt(reps)
            if abs(row["simulated_risk"] - row["exact_risk"]) > 6*row["simulation_se"]:
                raise ValueError("Monte Carlo risk check failed")
    with Path(__file__).with_name("fixed_design.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    for i in range(0, len(rows), 3):
        print(rows[i]["signal"], [round(r["exact_risk"], 3) for r in rows[i:i+3]])


if __name__ == "__main__":
    run()
