# Sharp jump-rate scaling for finite approximations of forced diffusion

<!-- summary:start -->
**In short.** The 46-dimensional two-color signal of forced-diffusion requires a hidden circle Brownian motion at equilibrium, so finite jump chains must raise their jump rate as error and dissipation vanish. Matching 91 sampled times with error and dissipation summing to delta requires and achieves mean jump rate and maximum exit rate of order delta^(-4/13). Matching full switch-time paths over a fixed window with total-variation error xi and dissipation s requires order min(s^(-4/9), xi^(-4/11)), crossing over at xi = s^(11/9). Matching all sampled strings (C_0, C_h, ..., C_{nh}) at any fixed spacing h > 0 with exact zero error and dissipation s still needs only order s^(-4/13).

`self-checked` · `proof` · `computation` · `no match found` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Full proof](PROOF.md) · [Verification script](check.py)

## Setting

In [forced-diffusion](../forced-diffusion/), a 46-dimensional two-color stationary law forces a hidden circular Brownian motion inside every equilibrium realization, yet admits finite irreducible reciprocal Markov chains at every positive dissipation rate s > 0. Here we determine the exact asymptotic cost — measured by both the stationary mean jump rate A and the maximum exit rate B — required to reproduce the signal at finite precision or finite dissipation across three observation protocols:

1. Matching 91 consecutive fixed-spacing color probabilities.
2. Matching the full continuous-time switching path over a fixed horizon.
3. Matching the infinite-horizon fixed-spacing process `(C_0, C_h, ..., C_{nh})` for all n ≥ 1 simultaneously.

## Three regimes of jump-rate divergence

Discretizing a circle Brownian motion onto an M-point ring requires jump rate A ≍ M² (spacing h_θ = 2π/M), while the leading harmonic-decay defect scales as O(M⁻²). Balancing the local phase-diffusion error against the two-switch and multi-window observables fixes the exact exponents across all three protocols (`check.py:exponent_identities`):

| Observation protocol | Budget | Optimal A and B |
| --- | --- | --- |
| 91 sampled times (or any fixed finite set) | TV error + dissipation ≤ δ | Θ(δ^(−4/13)) |
| 91 sampled times, exact zero error | dissipation ≤ s | Θ(s^(−4/13)) |
| Fixed-horizon full path (equilibrium) | TV error ≤ ξ | Θ(ξ^(−4/11)) |
| Fixed-horizon full path (equilibrium) | Hellinger error ≤ δ | Θ(δ^(−2/5)) |
| Fixed-horizon full path, exact zero error | dissipation ≤ s | Θ(s^(−4/9)) |
| Fixed-horizon full path, two budgets | TV error ≤ ξ and dissipation ≤ s | Θ(min(s^(−4/9), ξ^(−4/11))) |
| All sampled strings `(C_0, ..., C_{nh})`, exact | dissipation ≤ s (fixed h > 0) | Θ_h(s^(−4/13)) |

In the two-budget full-path regime, the crossover occurs at **ξ = s^(11/9)** (exponent 11/9 ≈ 1.222222):
- When ξ < s^(11/9), a finite reciprocal chain matching the exact all-time law achieves the optimal jump rate s^(−4/9) (exponent −4/9 ≈ −0.444444).
- When ξ ≥ s^(11/9), a purely equilibrium finite chain achieves the optimal jump rate ξ^(−4/11) (exponent −4/11 ≈ −0.363636).

`check.py:grid_diffusion_scaling` verifies the discrete M-gon diffusion generator numerically for M = 16, 32, 64, 128 and 256: the leading second-order harmonic defect `(1 − λ_1(M)/λ_1(∞)) · M²` converges to π²/3 ≈ 3.289868, confirming the M⁻² discretization scaling behind the exponents 4/13 ≈ 0.307692, 4/11 ≈ 0.363636, 2/5 = 0.400000 and 4/9 ≈ 0.444444.

## Collapsing the all-grid scaling gap to s^(-4/13)

Matching `(C_0, C_h, ..., C_{nh})` for **all n ≥ 1** at fixed spacing h > 0 lies between the 91-time lower bound c_h s^(−4/13) and the all-time upper bound C s^(−4/9). By shifting the origin on center 0 to concentrate the irrational rotation α on edge (0, 1), adding a uniform reserve `D_* I` (`D_* = C/p`) to each center's self-block, and attaching a five-point auxiliary quotient variable together with per-harmonic correction angles `ψ_k` (`Y_k = e^{i k θ} + q e^{i ψ_k}`) for the finite set F of active harmonics, all sampled products of arbitrary length are matched exactly by a single nonnegative finite chain at dissipation s with both mean jump rate and maximum exit rate of order **s^(−4/13)**.

Because α is irrational, every active harmonic satisfies `|(1 + exp(i k α))/2| < 1`, ensuring contractive correction along every auxiliary angle without creating fast refresh jumps. `check.py:allgrid_lift_identities` verifies this strict contraction for α = √2 − 1 across harmonics k = 1 through 12 (maximum modulus 0.995727 at k = 12) and checks the exact five-point auxiliary quotient identities (`μ g = 0`, `t_k s_k = 1`, `t_k (u − s_k) = 0`) to machine precision.
