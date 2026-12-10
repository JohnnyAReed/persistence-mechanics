"""
PyTorch Neural World-Model Persistence & Forward-Inverse Verifier.

Connects Persistence Mechanics to December 2026 world-model benchmarks:
- Long-horizon rollout drift vs. keyframe-anchored persistence (cf. World Labs Atlas)
- Exact autograd Jacobian split J = S + Omega (contraction vs. solenoidal vorticity)
- Evidence-constrained Forward-Inverse Gramian asymmetry E_retro / E_fwd
  along learned neural world-model dynamics (cf. World Action Verifier, arXiv:2604.01985)

Usage:
  python3 pipeline/world_model_persistence.py
  python3 pipeline/world_model_persistence.py --epochs 300 --horizon 8.0
"""

import argparse
import numpy as np
import torch
import torch.nn as nn
from scipy.linalg import expm, solve


def generate_nonlinear_trajectories(
    n_traj: int = 64,
    t_max: float = 6.0,
    dt: float = 0.02,
    seed: int = 42,
):
    """
    Generate ground-truth trajectories from a 2D nonlinear driven-damped
    excitable system with an invariant viability basin:
      dx1/dt = x2 + u1
      dx2/dt = -x1 + 0.8 * (1 - x1^2) * x2 + u2
    """
    rng = np.random.default_rng(seed)
    steps = int(t_max / dt)
    X = np.zeros((n_traj, steps, 2), dtype=np.float32)
    U = np.zeros((n_traj, steps, 2), dtype=np.float32)
    dX = np.zeros((n_traj, steps, 2), dtype=np.float32)

    for i in range(n_traj):
        x = rng.uniform(-1.5, 1.5, size=2)
        freq = rng.uniform(0.5, 1.5)
        amp = rng.uniform(0.0, 0.3)
        for k in range(steps):
            t = k * dt
            u = np.array([0.0, amp * np.sin(freq * t)])
            dx = np.array([
                x[1] + u[0],
                -x[0] + 0.8 * (1.0 - x[0] ** 2) * x[1] + u[1],
            ])
            X[i, k] = x
            U[i, k] = u
            dX[i, k] = dx
            x = x + dx * dt

    return X, U, dX


class NeuralWorldModel(nn.Module):
    """Continuous-time residual world model f_theta(x, u) -> dx/dt."""

    def __init__(self, state_dim: int = 2, action_dim: int = 2, hidden: int = 64):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(state_dim + action_dim, hidden),
            nn.Tanh(),
            nn.Linear(hidden, hidden),
            nn.Tanh(),
            nn.Linear(hidden, state_dim),
        )

    def forward(self, x: torch.Tensor, u: torch.Tensor) -> torch.Tensor:
        return self.net(torch.cat([x, u], dim=-1))


def train_world_model(X, U, dX, epochs: int = 250, lr: float = 2e-3, seed: int = 42):
    torch.manual_seed(seed)
    model = NeuralWorldModel()
    opt = torch.optim.Adam(model.parameters(), lr=lr)
    x_t = torch.from_numpy(X.reshape(-1, 2))
    u_t = torch.from_numpy(U.reshape(-1, 2))
    dx_t = torch.from_numpy(dX.reshape(-1, 2))

    for _ in range(epochs):
        opt.zero_grad()
        pred = model(x_t, u_t)
        loss = torch.mean((pred - dx_t) ** 2)
        loss.backward()
        opt.step()

    return model, float(loss.item())


def autograd_jacobian_split(model: NeuralWorldModel, x_np: np.ndarray, u_np: np.ndarray):
    """
    Compute exact Jacobian J = df_theta/dx via PyTorch autograd and split into:
      S     = 0.5 * (J + J^T)  (symmetric contraction / expansion)
      Omega = 0.5 * (J - J^T)  (antisymmetric solenoidal vorticity)
    """
    x = torch.tensor(x_np, dtype=torch.float32, requires_grad=True)
    u = torch.tensor(u_np, dtype=torch.float32)

    def f_single(x_in):
        return model(x_in.unsqueeze(0), u.unsqueeze(0)).squeeze(0)

    J = torch.autograd.functional.jacobian(f_single, x).detach().numpy()
    S = 0.5 * (J + J.T)
    Omega = 0.5 * (J - J.T)
    return J, S, Omega


def rollout_comparison(
    model: NeuralWorldModel,
    dt: float = 0.02,
    horizon: float = 12.0,
    keyframe_interval: int = 50,
    viability_radius: float = 2.8,
):
    """
    Compare:
      1. Pure autoregressive rollout (sliding-window drift)
      2. Keyframe-anchored rollout (periodic state re-grounding every `keyframe_interval` steps)
    Measure MSE, viability containment (||x|| <= viability_radius),
    learned vorticity ||Omega||_F, and local Gramian asymmetry E_retro / E_fwd.
    """
    steps = int(horizon / dt)
    x_true = np.array([1.2, 0.4], dtype=np.float64)
    x_auto = x_true.copy()
    x_key = x_true.copy()

    err_auto = []
    err_key = []
    vort_norms = []
    div_vals = []
    gramian_ratios = []

    B = np.eye(2)
    C = np.array([[1.0, 0.0]])  # Observe only x1 (partial macro-evidence)
    delta = np.array([0.5, 0.5])
    T_gram = 0.5

    for k in range(steps):
        t = k * dt
        u = np.array([0.0, 0.25 * np.sin(1.1 * t)])

        # Ground-truth step
        dx_true = np.array([
            x_true[1] + u[0],
            -x_true[0] + 0.8 * (1.0 - x_true[0] ** 2) * x_true[1] + u[1],
        ])
        x_true_next = x_true + dx_true * dt

        # Autoregressive rollout step
        with torch.no_grad():
            dx_auto = model(
                torch.tensor(x_auto, dtype=torch.float32).unsqueeze(0),
                torch.tensor(u, dtype=torch.float32).unsqueeze(0),
            ).squeeze(0).numpy()
            dx_key = model(
                torch.tensor(x_key, dtype=torch.float32).unsqueeze(0),
                torch.tensor(u, dtype=torch.float32).unsqueeze(0),
            ).squeeze(0).numpy()

        x_auto = x_auto + dx_auto * dt
        x_key = x_key + dx_key * dt

        if (k + 1) % keyframe_interval == 0:
            x_key = x_true_next.copy()

        x_true = x_true_next
        err_auto.append(np.linalg.norm(x_auto - x_true))
        err_key.append(np.linalg.norm(x_key - x_true))

        # Sample Jacobian split and Gramian asymmetry periodically
        if k % 25 == 0:
            J, S, Omega = autograd_jacobian_split(model, x_auto, u)
            vort_norms.append(float(np.linalg.norm(Omega, "fro")))
            div_vals.append(float(np.trace(S)))

            ts = np.linspace(0.0, T_gram, 100)
            dt_g = ts[1] - ts[0]
            Wc = np.zeros((2, 2))
            Wo = np.zeros((2, 2))
            for idx_t, tg in enumerate(ts):
                w = 0.5 if (idx_t == 0 or idx_t == len(ts) - 1) else 1.0
                Et = expm(J * tg)
                Wc += w * (Et @ B @ B.T @ Et.T) * dt_g
                Wo += w * (Et.T @ C.T @ C @ Et) * dt_g
            efwd = float(delta.T @ solve(Wc + 1e-8 * np.eye(2), delta))
            eretro = float(delta.T @ solve(Wo + 1e-8 * np.eye(2), delta))
            gramian_ratios.append(eretro / max(efwd, 1e-12))

    return {
        "mean_err_auto": float(np.mean(err_auto)),
        "max_err_auto": float(np.max(err_auto)),
        "mean_err_keyframe": float(np.mean(err_key)),
        "max_err_keyframe": float(np.max(err_key)),
        "mean_vorticity": float(np.mean(vort_norms)),
        "mean_divergence": float(np.mean(div_vals)),
        "median_gramian_ratio": float(np.median(gramian_ratios)),
        "viability_auto": bool(np.max(err_auto) <= viability_radius),
        "viability_keyframe": bool(np.max(err_key) <= viability_radius),
    }


def main():
    parser = argparse.ArgumentParser(description="PyTorch Neural World-Model Persistence & Verifier")
    parser.add_argument("--epochs", type=int, default=250)
    parser.add_argument("--horizon", type=float, default=12.0)
    args = parser.parse_args()

    X, U, dX = generate_nonlinear_trajectories()
    model, train_mse = train_world_model(X, U, dX, epochs=args.epochs)
    metrics = rollout_comparison(model, horizon=args.horizon)

    print("PyTorch Neural World-Model Persistence & Forward-Inverse Verification")
    print(f"Training MSE: {train_mse:.6f}")
    print(
        f"Autoregressive Rollout (T={args.horizon:.1f}s) | "
        f"mean_err={metrics['mean_err_auto']:.4f}, max_err={metrics['max_err_auto']:.4f}, "
        f"viable={metrics['viability_auto']}"
    )
    print(
        f"Keyframe-Anchored      (T={args.horizon:.1f}s) | "
        f"mean_err={metrics['mean_err_keyframe']:.4f}, max_err={metrics['max_err_keyframe']:.4f}, "
        f"viable={metrics['viability_keyframe']}"
    )
    print(
        f"Learned Geometry | mean ||Omega||_F={metrics['mean_vorticity']:.3f}, "
        f"mean div(f)={metrics['mean_divergence']:+.3f}, "
        f"median E_retro/E_fwd={metrics['median_gramian_ratio']:.2f}x"
    )


if __name__ == "__main__":
    main()
