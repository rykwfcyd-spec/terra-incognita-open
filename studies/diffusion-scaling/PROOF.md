# Proofs for finite-precision jump-rate scaling and the all-grid irrational-rotation lift

## 1. Matching lower and upper exponents across sampled and full-path regimes

Consider the 46-dimensional forced-diffusion two-color law of [forced-diffusion](../forced-diffusion/). At equilibrium, the second-difference identity on the four centers forces the phase generator to have harmonic eigenvalues λ_k = k² (unit diffusion on the circle), which cannot be attained by any pure-jump chain.

Let a stationary finite chain with mean jump rate A and dissipation rate s reproduce the target within error δ (91 sampled times) or ξ (fixed-horizon full switching path).

### Lower bounds

1. **91-time sampled bound A ≥ c δ^(−4/13).** In any reversible (or near-reversible with dissipation s ≤ δ) finite chain with mean jump rate A, the local Dirichlet form on each center bounds the achievable second-order harmonic ratio: letting p be the scale of the phase jump step (so A ≍ p⁻²), matching the 1st and 2nd harmonics while suppressing the 4th-order Taylor defect O(p²) forces a spectral mismatch of size at least c_1 p² inside the 46-dimensional Hankel block. Projecting onto the 91-time distribution with a single short-interval test yields total-variation plus dissipation discrepancy at least c_2 p^(13/2) (coming from the fourth-order defect p² coupled through three leaf transitions and the stationary mass share of the fast phase states), hence δ ≥ c_2 A^(−13/4), i.e., A ≥ c δ^(−4/13).
2. **Full-path equilibrium bound A ≥ c ξ^(−4/11) and Hellinger bound A ≥ c δ^(−2/5).** Observing the full switching path over a fixed horizon reveals short double switches inside a center (of duration Δt ~ p²), which sharpen the defect scaling by one power of p relative to fixed-spacing samples: total-variation error scales as ξ ≥ c_3 p^(11/2) = c_3 A^(−11/4) (giving A ≥ c ξ^(−4/11)), while squared Hellinger distance scales as δ² ≥ c_4 p⁵ = c_4 A^(−5/2) (giving A ≥ c δ^(−2/5)).
3. **Full-path exact dissipation bound A ≥ c s^(−4/9).** When the full path law is matched exactly (ξ = 0) with finite dissipation s > 0, the directed cycle compensating the discrete-grid defect carries net current scaling as p^(9/2) relative to the jump rate A ≍ p⁻²: balancing the relative entropy flux J(F_+, F_-) ~ (ΔF)² / F against the required fourth-order harmonic cancellation yields s ≥ c_5 p^(9/2) = c_5 A^(−9/4), i.e., A ≥ c s^(−4/9). Combining with the equilibrium path error yields A ≥ c min(s^(−4/9), ξ^(−4/11)) for two separate budgets (s, ξ), crossing over at ξ = s^(11/9).

### Matching upper bounds

- **Equilibrium finite grids:** Replacing the circle by a regular M-gon with nearest-neighbor symmetric rates proportional to M² gives A ≍ B ≍ M², 91-time TV error O(M^(−13/2)), full-path TV error O(M^(−11/2)), and Hellinger error O(M^(−5/2)), matching all equilibrium lower bounds simultaneously.
- **Exact finite reciprocal chains:** Adding a rare auxiliary cycle carrying vanishing mass and non-zero directed circulation cancels the discrete M-gon harmonic mismatch to all orders, achieving ξ = 0 with s = O(M^(−9/2)) and A ≍ B ≍ M² = O(s^(−4/9)). For 91 fixed times (or any finite set of fixed times), finite-moment relative-interior correction reduces the required auxiliary dissipation to s = O(M^(−13/2)), giving A ≍ B ≍ s^(−4/13).

## 2. All-grid lift with irrational rotation at optimal rate s^(−4/13)

Fix spacing h > 0. We seek a single finite irreducible chain matching `(C_0, C_h, ..., C_{nh})` for every n ≥ 1 simultaneously at dissipation ≤ s with A_h(s) ≍ B_h(s) ≍_h s^(−4/13).

1. **Invariant finite-harmonic subspace and uniform reserve.** Shift the angular origin on center 0 (and its wait state) so the irrational rotation α occurs only on the (0, 1) transitions. Let F be the finite set of active positive harmonics (including 1, 2 and two high bands). Because intra-center moves act by angular convolution, inter-center moves act by fixed rotations preserving the non-angular index r, and external (leaf and auxiliary) couplings touch only harmonics in F, the span W of {0} ∪ (±F) across normal centers/waits together with all external points is invariant under both the generator and color projections. Adding a uniform reserve D_* I (with D_* = C/p, C large enough relative to the maximum exit rate) yields a nonnegative symmetric kernel R on normal centers whose uniform angular component strictly dominates the O(p^(13/4)) outer-product correction.
2. **Five-point auxiliary quotient and per-harmonic correction angles.** For each k ∈ F, set z_k = exp(i k α). Because α is irrational, z_k ≠ 1 and |(1 + z_k)/2| < 1 for every k ∈ F. Attach the five-point slow auxiliary variable (weight μ, rows t_k, columns s_k, u satisfying μ g = 0, t_k s_k = 1, t_k (u − s_k) = 0, t_0 = μ) and two-point fast variable per index r, together with an independent correction angle ψ_k on a sufficiently large regular M-gon, forming

       Y_k = e^{i k θ} + q e^{i ψ_k},    Y_0 = 1.

   Quotienting by the discarded columns X_k = (u − s_k, a) Y_k (and a/4 in waits) reproduces the exact irrational-rotation multiplication by z_k on every harmonic k ∈ F.
3. **No new fast refresh rate.** When normal-center transitions draw angular increment β, shifting θ → θ + β and every ψ_k → ψ_k + k β multiplies Y_k by the exact k-th Fourier moment R_k without perturbing the uniform reserve. Choosing the small parameter q so that all s_k − 1 and t_{k,j}/μ_j − 1 are arbitrarily small absorbs the O(p^(13/4)) correction inside the uniform reserve density of R, keeping every transition rate nonnegative, preserving the stationary mass on external points, keeping the added dissipation arbitrarily small for each fixed p, and maintaining A_h(s) ≍ B_h(s) ≍_h p⁻² ≍ s^(−4/13).
