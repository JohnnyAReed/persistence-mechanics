# Real-World Empirical & Neural World-Model Pipeline

Non-toy empirical pipelines evaluating Persistence Mechanics on real empirical graphs and PyTorch neural world models.

## Setup
```bash
pip install -r pipeline/requirements.txt
```

## Scripts
1. `real_network_lrg.py`:
   - Computes Laplacian Renormalization Group (LRG) heat kernel `rho(tau)`, spectral entropy `S(tau)`, and specific heat capacity `C(tau)` to detect structural scale transitions `tau*` and spectral dimension `d_s`.
   - Computes the Shapley-weighted **Inheritance Index** (`1 - D_pre,post`) across Laplacian spectra, Forman-Ricci curvature, and 1D Betti number (`beta_1`) under 25% random vs. targeted betweenness shocks, comparing against Erdős–Rényi baselines.
   - Runs on bundled empirical networks (`Zachary Karate Club`, `Florentine Families`, `Davis Southern Women`, `Les Miserables`) or any custom edge list via `--edgelist path/to/graph.edgelist`.

2. `world_model_persistence.py`:
   - Trains a PyTorch continuous-time neural world model `f_theta(x, u) -> dx/dt` on nonlinear driven-damped trajectories.
   - Compares **pure autoregressive rollout** (sliding-window drift) against **keyframe-anchored rollout** (cf. World Labs *Atlas*, Dec 2026).
   - Uses PyTorch autograd to compute the exact Jacobian split `J = S + Omega` (contraction vs. solenoidal vorticity) and evidence-constrained **Forward–Inverse Gramian asymmetry** `E_retro / E_fwd` (cf. *World Action Verifier*, arXiv:2604.01985).
