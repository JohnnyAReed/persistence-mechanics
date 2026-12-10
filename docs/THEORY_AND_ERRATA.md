# Persistence Mechanics: Rectified Theory, Empirical Errata & Adjacent Literature

This document records the exact mathematical rectifications produced by running the `benchmarks/` falsification suite alongside recent 2026 results in stochastic thermodynamics, network renormalization, and world-model AI.

---

## 1. Three Empirical Errata & Their Mathematical Fixes

### Erratum 1: Unconditioned NESS Radial Currents vs. Conditioned Transients (`fhn_tur_test.py`)
* **Original Claim:** In a non-equilibrium steady state (NESS), an unconditioned boundary-layer inward retention current $j_{\text{rad}}$ satisfies a non-trivial TUR dissipation floor $\dot{\sigma}_{\text{ss}} \ge \frac{2}{\tau \cdot \eta}$.
* **What the Benchmark Caught:** In NESS ($\nabla \cdot \mathbf{J}_{\text{ss}} = 0$), any purely radial current $j_{\text{rad}} = -\mathbf{e}_r \cdot d\mathbf{x}$ is an exact gradient. By stationarity, $\langle j_{\text{rad}} \rangle = 0$ and $\eta_{\text{rad}} \approx 0.50$ across all $D \in [0.02, 0.40]$, yielding a trivial $0$ lower bound.
* **Rectification:**
  1. **Solenoidal NESS Currents:** Evaluating the counter-clockwise solenoidal shell current $j_{\text{sol}}$ breaks $\langle j \rangle = 0$ and yields a non-trivial TUR floor ($\text{TUR}_{\text{sol}} = 0.478\text{–}1.007 < \dot{\sigma}_{\text{ss}} = 8.59\text{–}81.06$).
  2. **Arbitrary-Initial-State Transient TUR:** Conditioning trajectories to start inside the boundary shell at $t=0$ over a short horizon $\tau_{\text{cond}} = 0.2$ breaks stationarity ($\eta_{\text{cond}} = 0.381\text{–}0.483$ for $D \le 0.20$) and directly satisfies the finite-time TUR for arbitrary initial states derived by **Liu, Gong, & Ueda** (*arXiv:1912.11797v2*, Aug 2026):
     $$\mathcal{Q}_T \equiv \frac{\operatorname{Var}[J]}{(T \, j(T))^2} \sigma_{\text{tot}} \ge 2 \quad (\text{measured } \mathcal{Q}_T = 82.95\text{–}1240.99 \ge 2).$$
  3. **Feedback Control Correction:** When an active feedback controller $\mathbf{u}(\mathbf{x})$ suppresses boundary fluctuations, **Honma & Van Vu** (*Phys. Rev. Lett.* 137, 160406 / *arXiv:2602.22651*, Oct 2026) show that the finite-time TUR requires adding a mutual-information term $\Delta\mathcal{I}$ alongside physical entropy production $\sigma_{\text{phys}}$.

---

### Erratum 2: Unconstrained Backward Steering vs. Evidence-Constrained Retrodiction (`lorenz_gramian_test.py`)
* **Original Claim:** Backward-time Controllability Gramian energy diverges relative to forward-time control energy.
* **What the Benchmark Caught:** Without conditioning on present observations, reversing unstable/dissipative modes along $e^{-At}$ shrinks unconstrained backward energy.
* **Rectification:** Agency asymmetry arises strictly under **evidence-preservation constraints** ($y(0) = C x(0)$ fixed). Comparing the forward Controllability Gramian $W_c(T)$ against the Observability Gramian $W_o(T)$ around the Lorenz-63 $C^+$ equilibrium shows that retrodictive conditioning along fast-decaying modes costs $10.49\times\text{–}169.25\times$ more energy than forward steering for $T \in [0.10, 1.00]$.
* **Adjacent World-Model Connection:** This matches the forward–inverse asymmetry exploited by **World Action Verifier** (*arXiv:2604.01985*, NeurIPS 2026), which decomposes world-model verification into state plausibility and sparse inverse action reachability.

---

### Erratum 3: HIT Coordination Exponent $\alpha \approx d_g < 1$ (`hit_scaling_test.py`)
* **Original Claim:** The Holographic Induction Theorem (HIT) achieves sublinear coordination scaling $O(\log N + N^\alpha)$ with $\alpha < 1$ by equating $\alpha \approx d_g$, where $d_g$ is the Fiedler spectral dimension ($\lambda_1 \sim N^{-2/d_g}$).
* **What the Benchmark Caught:** Across 6 unweighted connected graph families ($N \in [31, 512]$), $d_g \ge 1.001$ everywhere—and $d_g = 2.118$ (2D Grid), $4.140$ (Watts–Strogatz), and $19.787$ (Barabási–Albert).
* **Mathematical Explanation & Fix:** **Grimaldi, Gabrielli, & Villegas** (*arXiv:2610.11909*, Oct 2026) prove via Mohar's inequality ($\lambda_g \ge 4/(NL)$) that **every unweighted connected small-world graph satisfies $d_g \ge 2$**, and $d_g < 2$ requires couplings that weaken with scale. Because network equilibration/relaxation time scales as $\tau_{\text{eq}} \sim \lambda_1^{-1} \sim N^{2/d_g}$, the coordination overhead exponent $\alpha$ maps to the **gap exponent**:
  $$\alpha_{\text{eff}} = \frac{2}{d_g}.$$
  Under $\alpha_{\text{eff}} = 2/d_g$:
  * **1D / Tree architectures** ($d_g \le 2$) have $\alpha_{\text{eff}} \ge 1$ (`1.999` for 1D Cycle, `1.466` for Modular Ring, `1.069` for Binary Tree).
  * **2D+ and Small-World architectures** ($d_g > 2$) achieve sublinear scaling $\alpha_{\text{eff}} < 1$ (`0.944` for 2D Grid, `0.483` for Watts–Strogatz, `0.101` for Barabási–Albert).

---

## 2. Validated Core Mechanisms

1. **Non-Solenoidal Agency (`non_solenoidal_agency_test.py`):** Under an exact Helmholtz–Hodge split ($\mathbf{v} = -\nabla\Psi + \kappa \mathbf{v}_{\text{sol}}$), removing solenoidal circulation ($\kappa = 0$) collapses steady-state entropy production to residual discretization noise ($\dot{\sigma}_{\text{ss}} = 0.168 \pm 0.011$, $\langle j_{\text{sol}}\rangle = 0$), whereas full circulation ($\kappa = 1$) sustains $\dot{\sigma}_{\text{ss}} = 23.225 \pm 0.371$ and $\langle j_{\text{sol}}\rangle = +0.3429$.
2. **Dynamic Variational Boundaries (`boundary_contraction_test.py`):** Under Fisher-metric Riemannian gradient descent ($db/dt = -g(b)^{-1}\partial\mathcal{F}/\partial b$), a surge in upkeep cost ($\gamma_0: 0.15 \to 1.60$) drives an $84.5\%$ radius contraction ($2.588 \to 0.400$) with $100.0\%$ directional alignment and $98.2\%$ kernel containment.
3. **Long-Horizon Persistence in World Models:** The hierarchical keyframe vs. sliding-window drift trade-off in **Atlas** (World Labs, *arXiv:2612.12474*, Dec 2026) provides an empirical machine-learning analog to maintaining invariant viability kernels against autoregressive accumulation of perturbations.
