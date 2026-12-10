"""
Non-Solenoidal Agency Ablation Test (Section 3 & Section 6.2).

Uses an exact Helmholtz-Hodge decomposition of the 2D FitzHugh-Nagumo (FHN)
drift v(x) = -grad Psi(x) + kappa * v_sol(x), where:
  - -grad Psi(x) is an exact curl-free gradient flow (zero vorticity),
  - v_sol(v, w) = (-Omega * w, Omega * v) with Omega = (c + 1/c)/2 = 5/3 at c = 3
    is divergence-free (div v_sol = 0) and reproduces exact FHN at kappa = 1.0.

Uses 2nd-order Heun integration (dt = 0.001) to eliminate O(dt) Stratonovich
discretization bias in the stiff cubic drift. Sweeping kappa in [0, 0.25, 0.5, 0.75, 1.0]:
  - At kappa = 0 (||v_sol|| == 0), detailed balance holds and sigma_ss ~ 0.
  - Above the Hopf bifurcation (kappa >= 0.75), solenoidal circulation drives
    sustained sigma_ss > 0 and non-zero <j_sol>.
"""

import numpy as np


def fhn_hodge_drift(
    v: np.ndarray,
    w: np.ndarray,
    kappa: float = 1.0,
    c: float = 3.0,
    a: float = 0.7,
    b: float = 0.8,
    i_ext: float = 0.5,
):
    """Exact Helmholtz-Hodge split of FHN drift at parameter kappa in [0, 1]."""
    sym_coupling = 0.5 * (c - 1.0 / c)
    omega = 0.5 * (c + 1.0 / c)  # 5/3 at c = 3

    # Curl-free gradient component: -grad Psi(v, w)
    grad_v = c * (v - (v ** 3) / 3.0 + i_ext) - sym_coupling * w
    grad_w = (a - b * w) / c - sym_coupling * v

    # Divergence-free solenoidal component: v_sol(v, w)
    sol_v = -omega * w
    sol_w = omega * v

    dv = grad_v + kappa * sol_v
    dw = grad_w + kappa * sol_w
    return dv, dw, sol_v, sol_w


def heun_step(v, w, kappa, dt, sqrt_2d_dt, rng):
    """2nd-order Heun SDE step for additive noise."""
    n = len(v)
    dv1, dw1, _, _ = fhn_hodge_drift(v, w, kappa=kappa)
    nv = sqrt_2d_dt * rng.standard_normal(n)
    nw = sqrt_2d_dt * rng.standard_normal(n)
    v_pred = v + dv1 * dt + nv
    w_pred = w + dw1 * dt + nw
    dv2, dw2, _, _ = fhn_hodge_drift(v_pred, w_pred, kappa=kappa)
    v_next = v + 0.5 * (dv1 + dv2) * dt + nv
    w_next = w + 0.5 * (dw1 + dw2) * dt + nw
    return v_next, w_next


def run_non_solenoidal_ablation(
    kappas=(0.0, 0.25, 0.50, 0.75, 1.0),
    D: float = 0.10,
    dt: float = 0.001,
    t_burn: float = 15.0,
    tau: float = 5.0,
    n_traj: int = 1200,
    r_core: float = 1.6,
    r_outer: float = 2.0,
    seed: int = 42,
):
    rng = np.random.default_rng(seed)
    steps_burn = int(t_burn / dt)
    steps_tau = int(tau / dt)
    sqrt_2d_dt = np.sqrt(2.0 * D * dt)

    results = []
    for kappa in kappas:
        v = rng.normal(0.0, 0.5, size=n_traj)
        w = rng.normal(0.0, 0.5, size=n_traj)

        for _ in range(steps_burn):
            v, w = heun_step(v, w, kappa, dt, sqrt_2d_dt, rng)

        sigma_acc = np.zeros(n_traj)
        j_sol_acc = np.zeros(n_traj)
        v_sol_sq_acc = np.zeros(n_traj)

        for _ in range(steps_tau):
            v_next, w_next = heun_step(v, w, kappa, dt, sqrt_2d_dt, rng)

            v_mid = 0.5 * (v + v_next)
            w_mid = 0.5 * (w + w_next)
            dv_m, dw_m, sv_m, sw_m = fhn_hodge_drift(v_mid, w_mid, kappa=kappa)

            step_v = v_next - v
            step_w = w_next - w

            sigma_acc += (dv_m * step_v + dw_m * step_w) / D
            v_sol_sq_acc += (kappa ** 2) * (sv_m ** 2 + sw_m ** 2)

            r_mid = np.hypot(v_mid, w_mid)
            in_shell = (r_mid >= r_core) & (r_mid <= r_outer)
            r_safe = np.maximum(r_mid, 1e-8)
            j_sol_acc += np.where(in_shell, (-w_mid * step_v + v_mid * step_w) / r_safe, 0.0)

            v, w = v_next, w_next

        sigma_ss = float(np.mean(sigma_acc) / tau)
        sigma_se = float(np.std(sigma_acc / tau, ddof=1) / np.sqrt(n_traj))
        v_sol_rms = float(np.sqrt(np.mean(v_sol_sq_acc) / steps_tau))
        j_sol_mean = float(np.mean(j_sol_acc) / tau)

        results.append({
            "kappa": kappa,
            "v_sol_rms": v_sol_rms,
            "sigma_ss": sigma_ss,
            "sigma_se": sigma_se,
            "j_sol_mean": j_sol_mean,
        })
    return results


if __name__ == "__main__":
    rows = run_non_solenoidal_ablation()
    print("Non-Solenoidal Agency Ablation (D=0.10, tau=5.0, dt=0.001 Heun, n_traj=1200)")
    for r in rows:
        print(
            f"kappa={r['kappa']:.2f} | ||v_sol||_rms={r['v_sol_rms']:5.3f} | "
            f"sigma_ss={r['sigma_ss']:6.3f} +- {r['sigma_se']:.3f} | "
            f"<j_sol>={r['j_sol_mean']:+.4f}"
        )
