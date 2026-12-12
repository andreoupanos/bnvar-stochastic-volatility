"""Reproduce the fixed-design cycle calculations in Sections 3 and 5."""

import numpy as np

def cycle_laplacian(d):
    shift = np.roll(np.eye(d), 1, axis=1)
    return 2 * np.eye(d) - shift - shift.T

def check_paper_threshold():
    """Section 3 uses the same design and coefficients as Table 1."""
    d = q = 12
    T = 48
    tau_g = 8.0
    a = np.linspace(0.2 * T, 1.8 * T, q)
    lap = cycle_laplacian(d)
    eigenvalues = np.linalg.eigvalsh(lap)
    graph_precision = 1 + tau_g * eigenvalues[:, None]
    graph = a / (a + graph_precision)
    ridge = a / (a + 1)
    saving = np.sum(ridge**2 - graph**2)
    threshold = 27 * saving / (8 * tau_g)

    # Match bnvar_simulation_v1/theory/fixed_design.py. The first draw
    # generates the design there. Only its column lengths matter here.
    rng = np.random.default_rng(231121)
    rng.standard_normal((T, q))
    raw = rng.standard_normal((d, q))
    nodes = np.arange(d)[:, None]
    angle = 2 * np.pi * nodes / d
    patterns = {
        "Identical": np.tile(raw[0], (d, 1)),
        "Smooth": np.cos(angle) * raw[0] + np.sin(angle) * raw[1],
        "Unstructured": raw,
        "Alternating": (-1.0)**nodes * raw[0],
    }

    print("Section 3: twelve-node cycle, relative to unit-precision ridge")
    print(f"Variance saving: {saving:.6f}")
    print(f"Sufficient energy threshold: {threshold:.6f}")
    print("Pattern           Graph energy    Below threshold?")
    for name, initial in patterns.items():
        B = 3 * initial / np.linalg.norm(initial)
        # Count each edge once, including the edge from the last node to the first.
        energy = np.sum((B - np.roll(B, -1, axis=0))**2)
        trace = np.einsum("ik,ij,jk->", B, lap, B)
        np.testing.assert_allclose(energy, trace, atol=1e-12, rtol=1e-12, equal_nan=False)
        below = "yes" if energy < threshold else "no"
        print(f"{name:16} {energy:13.6f}    {below}")

def risk_per_equation(d, alternating):
    """Section 5 uses q = d, X'X = 48 I and unit error variance."""
    a = 48.0
    row_norm_sq = 0.75
    lap = cycle_laplacian(d)
    graph = 1 + 8 * np.linalg.eigvalsh(lap)
    graph[0], graph[-1] = 1.0, 33.0 # exact endpoint precisions for an even cycle
    # match the average marginal prior variance across the d nodes
    matched = d / np.sum(1 / graph)

    # Identical and alternating rows occupy cycle modes with eigenvalues
    # 0 and 4, respectively. All dimensions in this comparison are even.
    mode = -1 if alternating else 0
    signs = (-1.0)**np.arange(d) if alternating else np.ones(d)
    # With an isotropic design we can put the entire signal in column one.
    B = np.zeros((d, d))
    B[:, 0] = np.sqrt(row_norm_sq) * signs

    def components(precision, matrix):
        shrinkage = a / (a + precision)
        bias_sq = a * row_norm_sq * (1 - shrinkage[mode])**2
        # The q predictors and the division by d equations cancel since q = d.
        variance = np.sum(shrinkage**2)

        # Independently check both terms in the original node coordinates.
        S = np.linalg.solve(a * np.eye(d) + matrix, a * np.eye(d))
        bias = np.einsum("ij,jk->ik", S, B) - B
        direct = [a * np.sum(bias**2) / d, np.sum(S**2)]
        np.testing.assert_allclose([bias_sq, variance], direct,
                                   atol=1e-12, rtol=1e-12, equal_nan=False)
        return bias_sq, variance

    bg, vg = components(graph, np.eye(d) + 8 * lap)
    bu, vu = components(np.ones(d), np.eye(d))
    bm, vm = components(np.full(d, matched), matched * np.eye(d))
    return (bg + vg) / (bu + vu), (bg + vg) / (bm + vm), vu - vg, bg - bu

def check_dimensions():
    print("\nSection 5: risk ratios and changes per equation relative to unit ridge")
    print(" d  Rows          Graph/unit  Graph/matched  Variance saved  Extra squared bias")
    for d in (6, 12, 24):
        for alternating in (False, True):
            name = "Alternating" if alternating else "Identical"
            unit, matched, saved, extra = risk_per_equation(d, alternating)
            print(f"{d:2}  {name:12} {unit:11.6f} {matched:14.6f} {saved:15.6f} {extra:19.6f}")

if __name__ == "__main__":
    check_paper_threshold()
    check_dimensions()