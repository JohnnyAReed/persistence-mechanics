"""
HIT Network Scaling Test: Fiedler Spectral Dimension (d_g) & Rectified Coordination Exponent (alpha = 2/d_g).

Tests the Holographic Induction Theorem (HIT) across 6 unweighted graph families (N in [31, 512]):
1. Naive mapping (alpha ~ d_g < 1): FALSIFIED for all connected unweighted graphs, which satisfy
   d_g >= 1.0 (and d_g >= 2.0 for small-world graphs by Mohar's inequality; Grimaldi, Gabrielli,
   & Villegas, arXiv:2610.11909, Oct 2026).
2. Rectified mapping (alpha = 2 / d_g): Since equilibration/relaxation time scales as
   tau_eq ~ lambda_1^{-1} ~ N^{2 / d_g}, any architecture with d_g > 2 (2D+ grids, small-world,
   scale-free) achieves sublinear coordination scaling alpha = 2 / d_g < 1.
"""

import numpy as np
import networkx as nx
from scipy.linalg import eigvalsh


def fiedler_value(G: nx.Graph) -> float:
    L = nx.laplacian_matrix(G).astype(float).toarray()
    evals = eigvalsh(L)
    return float(evals[1])


def build_modular_ring(n: int, k_mod: int = 16) -> nx.Graph:
    G = nx.Graph()
    n_blocks = max(2, n // k_mod)
    for b in range(n_blocks):
        nodes = list(range(b * k_mod, (b + 1) * k_mod))
        for i in range(len(nodes)):
            for j in range(i + 1, len(nodes)):
                G.add_edge(nodes[i], nodes[j])
        u = b * k_mod
        v = ((b + 1) % n_blocks) * k_mod
        G.add_edge(u, v)
    return G


def fit_fiedler_dimension(sizes, lam1_vals):
    log_n = np.log(np.asarray(sizes, dtype=float))
    log_l = np.log(np.asarray(lam1_vals, dtype=float))
    slope, _ = np.polyfit(log_n, log_l, 1)
    d_g = -2.0 / slope
    alpha_eff = -slope  # 2 / d_g, relaxation-time scaling tau_eq ~ N^(2/d_g)
    return float(slope), float(d_g), float(alpha_eff)


def run_hit_scaling():
    families = {
        "1D Cycle": (
            [32, 64, 128, 256, 512],
            lambda n: nx.cycle_graph(n),
        ),
        "Modular Ring (k=16)": (
            [32, 64, 128, 256, 512],
            lambda n: build_modular_ring(n, 16),
        ),
        "Binary Tree": (
            [31, 63, 127, 255, 511],
            lambda n: nx.balanced_tree(2, int(np.log2(n + 1)) - 1),
        ),
        "2D Grid": (
            [30, 72, 132, 240, 506],
            lambda n: nx.grid_2d_graph(int(np.floor(np.sqrt(n))), int(np.ceil(n / int(np.floor(np.sqrt(n)))))),
        ),
        "Watts-Strogatz (k=4, p=0.1)": (
            [32, 64, 128, 256, 512],
            lambda n: nx.connected_watts_strogatz_graph(n, 4, 0.1, seed=42),
        ),
        "Barabasi-Albert (m=2)": (
            [32, 64, 128, 256, 512],
            lambda n: nx.barabasi_albert_graph(n, 2, seed=42),
        ),
    }

    results = []
    for name, (sizes, builder) in families.items():
        lam1s = []
        actual_sizes = []
        for n in sizes:
            G = builder(n)
            actual_sizes.append(G.number_of_nodes())
            lam1s.append(fiedler_value(G))
        slope, d_g, alpha_eff = fit_fiedler_dimension(actual_sizes, lam1s)
        results.append({
            "family": name,
            "n_min": actual_sizes[0],
            "n_max": actual_sizes[-1],
            "lam1_min": lam1s[0],
            "lam1_max": lam1s[-1],
            "slope": slope,
            "d_g": d_g,
            "alpha_eff": alpha_eff,
            "sublinear": alpha_eff < 1.0,
        })
    return results


if __name__ == "__main__":
    rows = run_hit_scaling()
    print("HIT Network Fiedler Dimension & Rectified Coordination Exponent (alpha_eff = 2/d_g)")
    for r in rows:
        tag = "SUBLINEAR (alpha_eff < 1)" if r["sublinear"] else "SUPER/LINEAR (alpha_eff >= 1)"
        print(
            f"{r['family']:28s} | N={r['n_min']:3d}..{r['n_max']:3d} | "
            f"lam1={r['lam1_min']:.4f}..{r['lam1_max']:.5f} | "
            f"d_g={r['d_g']:6.3f} | alpha_eff=2/d_g={r['alpha_eff']:.3f} | {tag}"
        )
