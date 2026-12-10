"""
2D Stochastic FitzHugh-Nagumo (FHN) NESS & Finite-Time TUR Dissipation Floor Test.

Tests Section 2.2-2.3 of Persistence Mechanics (with Aug-Oct 2026 TUR refinements):
1. Unconditioned radial boundary-shell current j_rad is an exact gradient in NESS,
   forcing <j_rad> = 0 and eta_rad ~ 0.50.
2. Counter-clockwise solenoidal shell current j_sol breaks <j> = 0 and satisfies the
   classical NESS TUR lower bound strictly below sigma_ss.
3. Short-horizon conditioned transient (tau_cond = 0.2, non-steady initial state in shell)
   breaks <j_in> = 0 and satisfies the arbitrary-initial-state finite-time TUR of
   Liu, Gong, & Ueda (arXiv:1912.11797v2): Var[J] / (T * j(T))^2 * sigma_tot >= 2.
   (Note: When active feedback control u(x) suppresses fluctuations, Honma & Van Vu,
   PRL 137, 160406 / arXiv:2602.22651, show an added mutual-information term is required.)
"""

import numpy as np


def fhn_drift(v: np.ndarray, w: np.ndarray, c: float = 3.0, a: float = 0.7, b: float = 0.8, i_ext: float = 0.5):
    dv = c * (v - (v ** 3) / 3.0 - w + i_ext)
    dw = (v + a - b * w) / c
    return dv, dw


def run_fhn_sweep(
    d_values=(0.02, 0.05, 0.10, 0.20, 0.40),
    dt: float = 0.002,
    t_burn: float = 15.0,
    tau: float = 5.0,
    tau_cond: float = 0.2,
    n_traj: int = 1500,
    r_core: float = 1.6,
    r_outer: float = 2.0,
    seed: int = 42,
):
    rng = np.random.default_rng(seed)
    steps_burn = int(t_burn / dt)
    steps_tau = int(tau / dt)
    steps_cond = int(tau_cond / dt)

    results = []
    for D in d_values:
        sqrt_2d_dt = np.sqrt(2.0 * D * dt)
        v = rng.normal(0.0, 0.5, size=n_traj)
        w = rng.normal(0.0, 0.5, size=n_traj)

        # Burn-in to reach non-equilibrium steady state (NESS)
        for _ in range(steps_burn):
            dv, dw = fhn_drift(v, w)
            v = v + dv * dt + sqrt_2d_dt * rng.standard_normal(n_traj)
            w = w + dw * dt + sqrt_2d_dt * rng.standard_normal(n_traj)

        # Unconditioned NESS run over [0, tau]
        sigma_acc = np.zeros(n_traj)
        j_rad_acc = np.zeros(n_traj)
        j_sol_acc = np.zeros(n_traj)

        for _ in range(steps_tau):
            dv0, dw0 = fhn_drift(v, w)
            v_next = v + dv0 * dt + sqrt_2d_dt * rng.standard_normal(n_traj)
            w_next = w + dw0 * dt + sqrt_2d_dt * rng.standard_normal(n_traj)

            # Midpoint Stratonovich evaluation
            v_mid = 0.5 * (v + v_next)
            w_mid = 0.5 * (w + w_next)
            dv_m, dw_m = fhn_drift(v_mid, w_mid)
            step_v = v_next - v
            step_w = w_next - w

            sigma_acc += (dv_m * step_v + dw_m * step_w) / D

            r_mid = np.hypot(v_mid, w_mid)
            in_shell = (r_mid >= r_core) & (r_mid <= r_outer)
            r_safe = np.maximum(r_mid, 1e-8)

            j_rad_acc += np.where(in_shell, (-v_mid * step_v - w_mid * step_w) / r_safe, 0.0)
            j_sol_acc += np.where(in_shell, (-w_mid * step_v + v_mid * step_w) / r_safe, 0.0)

            v, w = v_next, w_next

        sigma_ss = float(np.mean(sigma_acc) / tau)
        j_rad = j_rad_acc / tau
        j_sol = j_sol_acc / tau

        sol_mean = float(np.mean(j_sol))
        sol_var = float(np.var(j_sol, ddof=1))
        tur_sol = (2.0 / tau) * (sol_mean ** 2) / max(sol_var, 1e-12)
        eta_sol = float(np.mean(j_sol <= 0.0))
        eta_rad = float(np.mean(j_rad <= 0.0))

        # Conditioned transient (non-NESS initial state in shell) over tau_cond
        # Evaluates Liu-Gong-Ueda (arXiv:1912.11797v2) finite-time TUR: Q_T = Var(J)/(tau_cond*j_final)^2 * sigma_cond >= 2
        r_now = np.hypot(v, w)
        mask_shell0 = (r_now >= r_core) & (r_now <= r_outer)
        vc = v[mask_shell0].copy()
        wc = w[mask_shell0].copy()
        n_cond = len(vc)
        j_cond_acc = np.zeros(n_cond)
        sigma_cond_acc = np.zeros(n_cond)
        j_final_samples = np.zeros(n_cond)

        if n_cond > 0:
            for step in range(steps_cond):
                dv0, dw0 = fhn_drift(vc, wc)
                vc_next = vc + dv0 * dt + sqrt_2d_dt * rng.standard_normal(n_cond)
                wc_next = wc + dw0 * dt + sqrt_2d_dt * rng.standard_normal(n_cond)
                v_m = 0.5 * (vc + vc_next)
                w_m = 0.5 * (wc + wc_next)
                dv_m, dw_m = fhn_drift(v_m, w_m)
                step_v = vc_next - vc
                step_w = wc_next - wc
                r_m = np.maximum(np.hypot(v_m, w_m), 1e-8)

                dj = (-v_m * step_v - w_m * step_w) / r_m
                j_cond_acc += dj
                sigma_cond_acc += (dv_m * step_v + dw_m * step_w) / D
                if step == steps_cond - 1:
                    j_final_samples = dj / dt

                vc, wc = vc_next, wc_next

            eta_cond = float(np.mean(j_cond_acc <= 0.0))
            j_final_mean = float(np.mean(j_final_samples))
            var_j_cond = float(np.var(j_cond_acc, ddof=1))
            sigma_cond_tot = float(np.mean(sigma_cond_acc))
            q_t_lgu = (var_j_cond / max((tau_cond * j_final_mean) ** 2, 1e-12)) * sigma_cond_tot
        else:
            eta_cond = float("nan")
            q_t_lgu = float("nan")

        results.append({
            "D": D,
            "sigma_ss": sigma_ss,
            "rad_mean": float(np.mean(j_rad)),
            "eta_rad": eta_rad,
            "sol_mean": sol_mean,
            "tur_sol": tur_sol,
            "eta_sol": eta_sol,
            "n_cond": n_cond,
            "eta_cond": eta_cond,
            "Q_T_LGU": q_t_lgu,
        })
    return results


if __name__ == "__main__":
    rows = run_fhn_sweep()
    print("2D Stochastic FHN NESS & Arbitrary-Initial-State TUR Sweep (tau=5.0, tau_cond=0.2, n_traj=1500)")
    for r in rows:
        print(
            f"D={r['D']:.2f} | sigma_ss={r['sigma_ss']:6.2f} | "
            f"rad_mean={r['rad_mean']:+.5f}, eta_rad={r['eta_rad']:.3f} | "
            f"sol_mean={r['sol_mean']:+.3f}, TUR_sol={r['tur_sol']:.3f}, eta_sol={r['eta_sol']:.3f} | "
            f"eta_cond={r['eta_cond']:.3f}, Q_T(LGU)={r['Q_T_LGU']:6.2f} (n={r['n_cond']})"
        )
