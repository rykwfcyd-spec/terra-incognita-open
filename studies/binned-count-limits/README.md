# Toeplitz diffusion test, timing jitter, and binned-count recovery limits

<!-- summary:start -->
**In short.** A single Toeplitz matrix built from second differences of harmonic decay rates decides when an equilibrium two-color record forces hidden diffusion: the matrix must be singular and the all-ones vector must lie in its range, fixing the diffusion coefficient at 1/(e* T^+ e). On a single long record, ruling out equilibrium chains of jump rate A at error delta requires observation time of order (A/delta)^5 (1 + log(1/delta)) and timing precision of order (delta/A)^(11/4). Compressing switches into bin counts of width b adds a term b (A/delta)^(11/2), and bounding same-color flow asymmetry by K leaves an inverse-recovery modulus of order epsilon + min(1, A/log n)/log n with n = min(m, log(m/epsilon), log(1/K)).

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Full proof](PROOF.md) · [Verification script](check.py)

## Setting

Given the two-color forced-diffusion family of [forced-diffusion](../forced-diffusion/), we answer three structural and statistical questions:

1. Which harmonic decay spectra `(λ_0, ..., λ_m)` force a hidden diffusion, which admit pure-jump models, and what is the exact minimum jump rate?
2. How long must a single trajectory be observed — with exact switch times, jittered switch times, or binned switch counts — to rule out every equilibrium pure-jump chain of mean jump rate at most A?
3. When only binned switch counts are observed over m bins up to error ε, and hidden same-color flow asymmetry is bounded by K, how accurately is the continuous-time color path law determined?

## Two Toeplitz matrices decide diffusion and minimum jump rate

Let `T` be the m × m Toeplitz matrix built from the second differences of the harmonic decay rates `λ_k`, and let `Λ = (λ_{|j−k|})_{0 ≤ j, k ≤ m}`. Denote by `e_m` the all-ones vector of length m and by `T⁺` the Moore–Penrose pseudoinverse.

- **Realizability:** an equilibrium phase law matching `λ_0, ..., λ_m` exists if and only if `T ≥ 0`.
- **Forced diffusion criterion:** when `T` is singular, the conditional phase law inside every center is uniquely fixed without minimizing jump rate. Hidden diffusion is forced **if and only if `e_m ∈ im(T)`**, with exact diffusion coefficient `D = 1 / (e_m* T⁺ e_m)`. Singularity alone does not force diffusion: at `m = 2` with `λ_1 = 1, λ_2 = 0`, `T` is singular (`det T = 0`) yet `e_2 ∉ im(T)`, forcing a pure antipodal jump of rate `1/2` (`D = 0`).
- **Coexistence and non-Markov mixtures:** when `T > 0`, pure-jump realizations (`D = 0`) and diffusive realizations (`D > 0` up to `1/(e_m* T⁻¹ e_m)`) both exist, and mixing two realizations with distinct higher harmonic rates `λ_k` (`k > m`) breaks the Markov property of the phase alone (two-step factor differs from one-step squared by `(a − b)²/4 > 0`).
- **Minimum pure-jump rate:** `c* = min { c : c e_{m+1} e_{m+1}* − Λ ≥ 0 }` (infinite when diffusion is forced).

`check.py:toeplitz_regimes` verifies all four regimes explicitly:
- `m = 2, λ = (0, 1, 4)`: singular `T`, `e_2 ∈ im(T)`, `D = 1.000000`, `c* = ∞`.
- `m = 2, λ = (0, 1, 0)`: singular `T`, `e_2 ∉ im(T)`, `D = 0`, `c* = 0.500000`.
- `m = 2, λ = (0, 1, 2)`: positive definite `T`, `D_max = 0.500000`, `c* = 1.000000`, non-Markov mixture defect verified (`> 0`).
- `m = 3, λ = (0, 1, 4, 9)`: singular `T`, `e_3 ∈ im(T)`, `D = 1.000000`.

## Single-record detection time, timing jitter, and binned counts

For a single trajectory of duration U against all equilibrium pure-jump chains of mean jump rate at most A ≥ 1 at minimax error δ (small), let `M = (A/δ)^(1/4)`:

- **Exact switch times:** optimal observation time is **Θ((A/δ)⁵ (1 + log(1/δ)))**, achieved by a test using only the switch count and a fixed finite set of unit-window score averages (without requiring a mixing-time bound). Allowing dissipation rate S leaves a sharp long-time residual error weight **Θ(min(1, A, A^(9/13) S^(4/13)))**.
- **Timing jitter:** if switch times may be shifted arbitrarily while preserving count and order, the exact-time detection order `(A/δ)⁵ (1 + log(1/δ))` is preserved if and only if the jitter bound is at most **Θ((δ/A)^(11/4))** (exponent 11/4 = 2.750000).
- **Binned switch counts:** reporting only the number of color switches in each bin of width b gives optimal observation time

      Θ(((A/δ)⁵ + b (A/δ)^(11/2)) (1 + log(1/δ))),

  with bin-width penalty exponent 11/2 = 5.500000 and crossover bin width `b ~ (δ/A)^(1/2)`. The dissipation threshold preserving this detection time is **δ min(M⁻⁹, M⁻¹¹/b)** across all bin widths up to arbitrary polynomial time (`check.py:detection_and_jitter`).

## Inverse recovery under bounded same-color flow asymmetry

Suppose a stationary pure-jump candidate on a standard Borel space has mean jump rate at most A, same-color flow asymmetry `κ⁰ = (1/2) ∫ (√dJ⁰ − √d(J⁰)^t)² ≤ K`, and matches the joint law of the initial color and all m bin switch counts (fixed bin width b) within total-variation distance ε. Then the sharp worst-case total-variation distance D between the candidate and target color-path laws on `[0, T]` satisfies

    D ≍ ε + f_A(log n),    f_A(x) = min(1, A/x) / x,    n = min{m, log(m/ε), log(1/K)}.

The same order holds when κ⁰ is replaced by the same-color flow relative entropy `D(J⁰ ‖ (J⁰)^t) ≤ K`. In particular, even when all bin-count distributions match **exactly** for every length (`ε = 0, m = ∞`), any positive same-color flow asymmetry K > 0 leaves an unavoidable path error of order `f_A(log log(1/K))` (`check.py:asymmetry_modulus`).
