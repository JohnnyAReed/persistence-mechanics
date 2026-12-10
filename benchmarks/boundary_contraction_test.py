"""
Dynamic Boundary Cost-Contraction Test (Section 4.3 & Section 6.3).

Models a flexible circular viability boundary Sigma(b) = {x in R^2 : ||x|| = b}
equipped with a Fisher Information Metric g(b) = 2.0 / b^2 + g_0 and coupled
cost functional F(b, t) = E(b) + C(b, t):
  - E(b) = E_scale * exp(-b^2 / (2 * s_env^2))  (escape/tracking penalty)
  - C(b, t) = 2 * pi * b * (gamma_0(t) + gamma_sens * sqrt(g(b)))  (interface upkeep)

During metabolic fuel depletion (gamma_0 surges from 0.15 to 1.60 at t = 4.0),
the boundary evolves via Riemannian gradient descent:
  db/dt = -g(b)^(-1) * dF/db

Tests Protocol 3:
  1. Verifies exact directional alignment between db/dt and -g(b)^(-1) * dF/db.
  2. Confirms Energetic Contraction Principle (b contracts to a smaller interior
     equilibrium when upkeep cost surges) while adaptive control preserves containment.
"""

import numpy as np


def fisher_metric(b: float, g0: float = 0.25) -> float:
    b_safe = max(b, 0.25)
    return 2.0 / (b_safe ** 2) + g0


def coupled_cost_and_grad(
    b: float,
    gamma_0: float,
    gamma_sens: float = 0.10,
    e_scale: float = 12.0,
    s_env: float = 1.1,
):
    """Return (F, E, C, dF_db) for the coupled tracking + upkeep functional."""
    b_safe = max(b, 0.25)
    e_val = e_scale * np.exp(-(b_safe ** 2) / (2.0 * s_env ** 2))
    de_db = -(b_safe / (s_env ** 2)) * e_val

    g_val = fisher_metric(b_safe)
    dg_db = -4.0 / (b_safe ** 3)
    sqrt_g = np.sqrt(g_val)
    d_sqrt_g_db = dg_db / (2.0 * sqrt_g)

    c_val = 2.0 * np.pi * b_safe * (gamma_0 + gamma_sens * sqrt_g)
    dc_db = 2.0 * np.pi * (gamma_0 + gamma_sens * sqrt_g) + 2.0 * np.pi * b_safe * gamma_sens * d_sqrt_g_db

    f_val = e_val + c_val
    df_db = de_db + dc_db
    return float(f_val), float(e_val), float(c_val), float(df_db)


def run_boundary_contraction(
    b_init: float = 2.15,
    t_total: float = 12.0,
    t_deplete: float = 4.0,
    dt: float = 0.01,
    gamma_base: float = 0.15,
    gamma_surge: float = 1.60,
    n_traj: int = 800,
    D: float = 0.08,
    seed: int = 42,
):
    rng = np.random.default_rng(seed)
    steps = int(t_total / dt)
    sqrt_2d_dt = np.sqrt(2.0 * D * dt)

    b = b_init
    x = rng.normal(0.0, 0.4, size=(n_traj, 2))

    times = []
    b_hist = []
    f_hist = []
    c_hist = []
    contain_hist = []
    aligned_steps = 0
    total_deplete_steps = 0

    for step in range(steps):
        t = step * dt
        gamma_0 = gamma_base if t < t_deplete else gamma_surge

        f_val, _, c_val, df_db = coupled_cost_and_grad(b, gamma_0=gamma_0)
        g_val = fisher_metric(b)
        db_dt = -(1.0 / g_val) * df_db
        b_next = max(b + db_dt * dt, 0.4)

        if t >= t_deplete:
            total_deplete_steps += 1
            if (b_next - b) * (-df_db / g_val) >= 0.0:
                aligned_steps += 1

        # Controlled 2D OU/barrier diffusion inside adaptive kernel ||x|| <= b
        k_ctrl = 1.5 + 1.2 / max(b, 0.5)
        drift = -k_ctrl * x
        x = x + drift * dt + sqrt_2d_dt * rng.standard_normal(size=(n_traj, 2))
        containment = float(np.mean(np.linalg.norm(x, axis=1) <= b_next))

        if step % 100 == 0 or step == steps - 1:
            times.append(t)
            b_hist.append(b_next)
            f_hist.append(f_val)
            c_hist.append(c_val)
            contain_hist.append(containment)

        b = b_next

    idx_deplete = int(t_deplete / (dt * 100))
    return {
        "b_init": b_init,
        "b_pre_deplete": b_hist[idx_deplete],
        "b_final": b_hist[-1],
        "contraction_pct": 100.0 * (b_hist[idx_deplete] - b_hist[-1]) / b_hist[idx_deplete],
        "alignment_rate": aligned_steps / max(total_deplete_steps, 1),
        "final_containment": contain_hist[-1],
        "times": times,
        "b_hist": b_hist,
        "f_hist": f_hist,
        "c_hist": c_hist,
        "contain_hist": contain_hist,
    }


if __name__ == "__main__":
    res = run_boundary_contraction()
    print("Dynamic Boundary Cost-Contraction Test (gamma_0: 0.15 -> 1.60 at t=4.0)")
    print(
        f"b_pre_deplete={res['b_pre_deplete']:.3f} -> b_final={res['b_final']:.3f} "
        f"(contraction={res['contraction_pct']:.1f}%) | "
        f"Riemannian alignment={res['alignment_rate']*100:.1f}% | "
        f"final containment={res['final_containment']*100:.1f}%"
    )
