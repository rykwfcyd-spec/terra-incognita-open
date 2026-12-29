# A Toeplitz matrix test for hidden diffusion and minimum jump rate

<!-- summary:start -->
**In short.** In a family of two-color equilibrium signals governed by the first m harmonic decay rates of a hidden circle phase, a single m-by-m Toeplitz matrix built from second differences of those rates decides what every equilibrium machine must do. An equilibrium realization exists if and only if the matrix is positive semidefinite. When it is singular, hidden diffusion is forced if and only if the all-ones vector lies in its range, fixing the diffusion coefficient at 1/(e* T^+ e); otherwise pure jumps suffice, and a second Toeplitz matrix gives the exact minimum pure-jump rate.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Full proof](PROOF.md) · [Verification script](check.py)

## Setting

In [forced-diffusion](../forced-diffusion/), a single 46-dimensional two-color stationary law forces a hidden circular Brownian motion at equilibrium. Here we generalize that architecture to an infinite family of two-color signals of reflected rank r = 18m + 10 (m ≥ 2), parameterized by the first m harmonic decay rates λ₁ = 1, λ₂, ..., λ_m of the hidden circle phase, and determine — purely from two finite Toeplitz matrices — when an equilibrium realization exists, when hidden diffusion is forced, when pure jumps suffice, and what exact minimum jump rate is required.

## The r = 18m + 10 two-color family

Keep the four square corners (alternating red and blue) with irrational rotation α on one edge and private waiting rooms at every location, and attach m + 1 leaves to corner 0 with nonnegative angular weights

    b₁(x) = 1 − cos x,    b_k(x) = [k²(1 − cos x) − (1 − cos k x)] / 2  (2 ≤ k ≤ m),
    B = 2 + sum_{k=2}^m k²,    b_{m+1}(x) = B − sum_{k=1}^m b_k(x).

Assign location rates d_v = (m²)^(v+1) for v = 0, ..., m + 4 and time-change scales a_v = d_v / (2 R_v). Constants plus harmonics 1 through m on the four centers together with the m + 1 leaves and their waiting rooms span a closed invariant subspace of dimension r = 2[4(2m + 1) + (m + 1)] = 18m + 10 (r = 46 at m = 2, 64 at m = 3, 82 at m = 4).

From the exact probabilities of 36m + 19 consecutive color readings at any fixed positive spacing, a non-circular sequence of color projections and waiting-room limits extracts the location indicators and circle coordinate Z = W₁ (|Z| = 1, W_k = Z^k), showing that in every equilibrium realization the conditioned stay-in-center semigroup obeys `S_t Z^k = exp(−a_i λ_k t) Z^k` for 1 ≤ k ≤ m. `check.py:verify_reference_family` constructs the explicit reversible generator of dimension 46, 64 and 82 (m = 2, 3, 4), verifies detailed balance, and recovers every λ_k from the color-projected block `L = E_0 Q E_0 + E_1 Q E_1` to machine precision.

## Two Toeplitz matrices decide diffusion and minimum jump rate

Set λ₀ = 0, λ_{−k} = λ_k, and define the second differences `h_j = (λ_{j+1} − 2 λ_j + λ_{|j−1|})/2` (so h₀ = 1). Form the m × m Toeplitz matrix `T = (h_{|j−k|})_{0 ≤ j, k < m}` and the (m + 1) × (m + 1) matrix `Λ = (λ_{|j−k|})_{0 ≤ j, k ≤ m}`. Denote by `e_n` the all-ones vector of length n and by `T⁺` the Moore–Penrose pseudoinverse.

1. **Realizability:** An equilibrium realization exists if and only if `T ≥ 0` (equivalently, λ_k = ∫ [1 − T_k(1 − y)]/y dβ(y) for a probability measure β on [0, 2]).
2. **Forced diffusion criterion:** When `T` is singular, the conditional phase law inside every center is uniquely determined in every equilibrium realization — without minimizing jump rate. Hidden Brownian diffusion is forced **if and only if `e_m ∈ im(T)`**, with unique diffusion coefficient `D = 1 / (e_m* T⁺ e_m)`. Singularity alone does not force diffusion: at m = 2, λ = (0, 1, 0), `T` is singular yet `e_2 ∉ im(T)`, forcing pure antipodal jumps at rate 1/2 (`D = 0`).
3. **Minimum pure-jump rate:** The minimum center phase jump rate over all pure-jump equilibrium realizations is

       c* = min { c : c e_{m+1} e_{m+1}* − Λ ≥ 0 },

   finite whenever diffusion is not forced, and yielding global stationary mean jump rate `A* = [6 + (4/5) c*] / Z_0`. Restricting −Λ to e_{m+1}^⊥ in the adjacent-difference basis B yields the exact identity `B^T (−Λ) B = 2 T`.

`check.py:verify_toeplitz_criterion` checks `B^T (−Λ) B = 2 T` across m = 2, 3, 4, verifies the Schur-complement formula for `c*`, reconstructs the unique Vandermonde support of `ρ` on singular matrices, and tests six benchmark spectra:

| Spectrum (λ₀, ..., λ_m) | T status | e_m ∈ im(T) | Forced / max D | Minimum pure-jump c* |
| --- | --- | --- | --- | --- |
| (0, 1, 4) | singular | yes | forced D = 1.000000 | ∞ |
| (0, 1, 0) | singular | no | forced D = 0.000000 | 0.500000 |
| (0, 1, 2) | T > 0 | yes | D ∈ [0, 0.500000] | 1.000000 |
| (0, 1, 3, 5) | T > 0 | yes | D ∈ [0, 0.500000] | 2.750000 |
| (0, 1, 3, 5, 8) | singular | yes | forced D = 0.500000 | ∞ |
| (0, 1, 2, 1) | singular | no | forced D = 0.000000 | 1.000000 |

## Coexistence and non-Markov mixtures when T > 0

Whenever `T > 0`, pure-jump realizations (`D = 0`) and diffusive realizations (`D ∈ (0, 1/(e_m* T⁻¹ e_m)]`) coexist with identical harmonic rates λ₁, ..., λ_m and hence identical two-color laws at all times. Moreover, two such realizations differ on some higher harmonic k > m; taking an equal-weight mixture (switching labels reversibly inside a leaf so the full chain stays irreducible) preserves uniform phase marginality and all two-color probabilities while breaking the Markov property of the phase coordinate alone: the two-step k-th harmonic multiplier exceeds the square of the one-step multiplier by `(e^{−a t} − e^{−b t})² / 4 > 0`.

At m = 2, λ = (0, 1, 2), mixing the pure-jump model (±π/2 jumps at rate 1/2 each, λ₃ = 1) with the maximally diffusive model (D = 1/2 plus antipodal jumps at rate 1/4, λ₃ = 5) at t = 0.25 produces a non-Markov defect of **0.060589** while matching λ₁ = 1 and λ₂ = 2 identically (`check.py:verify_non_markov_mixture`).
