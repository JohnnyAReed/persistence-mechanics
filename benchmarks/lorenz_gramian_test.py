"""
Lorenz-63 Controllability vs. Observability Gramian Asymmetry Test.

Linearizes the Lorenz-63 system around the C+ equilibrium:
  sigma = 10, rho = 28, beta = 8/3
and compares:
  - Forward control energy E_fwd = x^T W_c(T)^{-1} x
  - Evidence-preserving retrodiction energy E_retro = x^T W_o(T)^{-1} x
    (where W_o(T) = int_0^T e^{A^T t} C^T C e^{A t} dt with C = [1, 0, 0])

Connects operational agency asymmetry in Persistence Mechanics (Axiom III)
to forward-inverse asymmetry in self-improving world models (World Action
Verifier, Liu et al., arXiv:2604.01985, NeurIPS 2026).
"""

import numpy as np
from scipy.linalg import expm, solve


def lorenz_jacobian_cplus(sigma: float = 10.0, rho: float = 28.0, beta: float = 8.0 / 3.0):
    c_xy = np.sqrt(beta * (rho - 1.0))
    c_z = rho - 1.0
    A = np.array([
        [-sigma, sigma, 0.0],
        [rho - c_z, -1.0, -c_xy],
        [c_xy, c_xy, -beta],
    ])
    return A


def compute_gramians(A: np.ndarray, B: np.ndarray, C: np.ndarray, T: float, n_quad: int = 400):
    ts = np.linspace(0.0, T, n_quad)
    dt = ts[1] - ts[0]
    W_c = np.zeros_like(A)
    W_o = np.zeros_like(A)
    BBt = B @ B.T
    CtC = C.T @ C

    for i, t in enumerate(ts):
        weight = 0.5 if (i == 0 or i == n_quad - 1) else 1.0
        Et = expm(A * t)
        W_c += weight * (Et @ BBt @ Et.T) * dt
        W_o += weight * (Et.T @ CtC @ Et) * dt

    return W_c, W_o


def run_lorenz_gramian_test(horizons=(0.10, 0.25, 0.50, 0.75, 1.00)):
    A = lorenz_jacobian_cplus()
    eigvals, eigvecs = np.linalg.eig(A)
    idx_fast = int(np.argmin(eigvals.real))
    v_fast = eigvecs[:, idx_fast].real
    v_fast = v_fast / np.linalg.norm(v_fast)

    B = np.eye(3)
    C = np.array([[1.0, 0.0, 0.0]])
    delta = np.array([1.0, 1.0, 1.0])

    results = []
    for T in horizons:
        W_c, W_o = compute_gramians(A, B, C, T)
        e_fwd = float(delta.T @ solve(W_c, delta))
        e_retro_fast = float(v_fast.T @ solve(W_o, v_fast))
        results.append({
            "T": T,
            "E_fwd": e_fwd,
            "E_retro_fast": e_retro_fast,
            "ratio_retro_fwd": e_retro_fast / e_fwd,
            "cond_Wc": float(np.linalg.cond(W_c)),
            "cond_Wo": float(np.linalg.cond(W_o)),
        })
    return eigvals, results


if __name__ == "__main__":
    eigvals, rows = run_lorenz_gramian_test()
    print("Lorenz-63 C+ Eigenvalues:", np.round(eigvals, 3))
    for r in rows:
        print(
            f"T={r['T']:.2f} | E_fwd={r['E_fwd']:8.2f} | "
            f"E_retro(fast)={r['E_retro_fast']:8.2f} | "
            f"ratio(retro/fwd)={r['ratio_retro_fwd']:6.2f}x"
        )
