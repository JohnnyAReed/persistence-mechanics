# Numerical Benchmarks & Falsification Suite

Reproducible Python scripts testing the empirical falsification protocols and theoretical rectifications of Persistence Mechanics.

## Setup
```bash
pip install -r benchmarks/requirements.txt
```

## Scripts
- `fhn_tur_test.py`: 2D stochastic FitzHugh–Nagumo NESS & transient sweep (`D in [0.02, 0.40]`). Demonstrates why unconditioned radial `j_rad` averages to `0` (exact gradient), while counter-clockwise solenoidal shell current `j_sol` satisfies the classical TUR and conditioned transients (`tau = 0.2`) satisfy the arbitrary-initial-state finite-time TUR of Liu, Gong, & Ueda (`arXiv:1912.11797v2`, `Q_T >= 2`).
- `non_solenoidal_agency_test.py`: Exact Helmholtz–Hodge split (`v = -grad(Psi) + kappa * v_sol`, `kappa in [0, 1]`) on 2D FitzHugh–Nagumo using 2nd-order Heun integration. Shows steady-state entropy production collapses at `kappa = 0` (`||v_sol|| = 0`) and turns on above the Hopf bifurcation.
- `boundary_contraction_test.py`: Dynamic circular viability boundary `Sigma(b)` evolving under Fisher Information Metric gradient descent (`db/dt = -g(b)^{-1} dF/db`) as interface upkeep `gamma_0` surges (`0.15 -> 1.60`), verifying `84.5%` contraction with `100.0%` Riemannian alignment and `98.2%` containment.
- `lorenz_gramian_test.py`: Linearized Lorenz-63 Controllability (`W_c`) vs. Observability (`W_o`) Gramians around `C+`, showing evidence-preserving retrodictive conditioning (`y(0)` fixed) costs `10.5x–169.3x` more than forward steering—paralleling forward–inverse asymmetry in *World Action Verifier* (`arXiv:2604.01985`).
- `hit_scaling_test.py`: Spectral Fiedler dimension `d_g` across 6 unweighted graph families (`N in [31, 512]`). Confirms `d_g >= 1` for all unweighted graphs (and `d_g >= 2` for small-world graphs by Mohar's inequality, `arXiv:2610.11909`), falsifying `alpha ~ d_g < 1` while validating the rectified relaxation-time exponent `alpha_eff = 2/d_g < 1` for 2D+ and small-world architectures.
