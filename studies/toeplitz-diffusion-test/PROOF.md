# Complete proof of the Toeplitz diffusion criterion and minimum pure-jump rate

## 1. The r = 18m + 10 two-color family and non-circular phase extraction

Fix m ≥ 2 and real numbers λ₀ = 0, λ₁ = 1, λ₂, ..., λ_m. Start from the four-center square architecture of [forced-diffusion](../forced-diffusion/) with irrational rotation α on one edge and private waiting rooms at every location. Attach m + 1 leaves to center 0 with angular densities

    b₁(x) = 1 − cos x,    b_k(x) = [k²(1 − cos x) − (1 − cos k x)] / 2  (2 ≤ k ≤ m),
    B = 2 + sum_{k=2}^m k²,    b_{m+1}(x) = B − sum_{k=1}^m b_k(x).

Because |sin(k x / 2)| ≤ k |sin(x / 2)|, every b_k(x) is nonnegative, and b₁ + ... + b_{m+1} ≡ B. Original masses are 1/5 on each of the four centers and average(b_j)/(5B) on leaf j (so total center mass is 4/5 and total leaf mass is 1/5). Set location exit rates d_v = (m²)^(v+1) for v = 0, ..., m + 4 and time-change multipliers a_v = d_v / (2 R_v), with global normalization Z_0 = sum_v μ_v (1/a_v + R_v). Constants plus harmonics ±1, ..., ±m on the four centers together with the m + 1 leaves and all waiting rooms form a closed Q-invariant and color-invariant subspace of dimension r = 2[4(2m + 1) + (m + 1)] = 18m + 10.

**Non-circular word extraction.** Let L = E_0 Q E_0 + E_1 Q E_1 be the same-color block and F = Q − L the color-switching block. In any stationary reversible Markov realization on a standard Borel space matching the exact joint distribution of 2(r − 2) + 3 = 36m + 19 consecutive readings at a fixed positive spacing τ:

1. Work first in the word span U, possibly smaller than the formal space of dimension r. Starting with two color indicators, growth stops at the first plateau, within r−2 steps. Polynomial interpolation on the real spectrum recovers Q from one time step. Reflected Gram matrices at gaps 0, 1 and 2 give an isometry J intertwining color and the time step (the squared intertwining error vanishes). Positive self-adjoint roots give all times by [grid recovery](../finite-motion/lean/README.md) applied to U. Thus Q and its same-color compression L are nonpositive on U. The different-color derivative F and the killed semigroup exp(tL) preserve positivity by small-step limits. Images of elements of U are bounded since word predictions are bounded.
2. Polynomial interpolation of L on 1 separates host constants o_v and the sum of waiting indicators h_v. First λ_k ≥ −4: otherwise F² on leaf k has a nonzero harmonic at center 1 with positive L eigenvalue −d₁−a₁λ_k, impossible on U. Therefore P_T = exp(T(L+I)) sends F o_v to h_v in the limit: its only possible nonconstant host terms are at center zero and decay at rate at least d₀/3 > 1 before rescaling. On waiting constants the limit of P_T F exp(tL) F acts diagonally by γ_v exp(−td_v), γ_v = d_v/2. At t = 1/d_v the unique maximum is at v. Iterating with normalization from the sum extracts nonnegative h_v, hence o_v = F h_v/γ_v. Orthogonality and sum one make these indicators.
3. F on a leaf indicator is supported on its waiting room and center zero by positivity and orthogonality. It equals one on that waiting room by summing the different-color rates there. Subtracting the waiting indicator gives the nonnegative leaf profile at zero. Triangular elimination gives the cosines there. Comparing each bounded cosine with ±M o₀ under exp(tL) yields λ_k ≥ 0. Now P = lim P_T is the waiting projection. Interpolating A = F P F (host multipliers γ_v) separates transported harmonics algebraically. Rotation around the loop supplies the sines by irrationality, and PF transfers them to waiting rooms. Hence U is the full space.

   To verify support without assuming an upper bound on λ_k, start with center 2. Its color contains only hosts 0 and 2 among main positions. Applying (A/γ₂)^n to the color bound isolates support at 2. Next take v = 2 and then v = 1. For a harmonic f supported there, F f splits into a waiting term and transfers Y_l, Y_u to neighbors with γ_l < γ_u. Positivity bounds its image by M JF o_v. Applying A removes the waiting term and powers normalized by γ_u isolate Y_u on u. Thus Y_l is supported on the two neighbors. For the positive different-color step F_h divided by h, Cauchy gives

       |F_h Jf|² ≤ (F_h J o_v) F_h |Jf|².

   On u the first factor tends in L² to a_u, and the second is bounded by M² times the first. By symmetry its integral on u tends to a_v ‖Jf‖². Thus the squared norm there is at most a_u a_v ‖Jf‖² = ‖Y_u‖² by detailed balance. Orthogonality leaves no component of Y_l there. This proves support at all centers. Transporting nonnegative leaf profiles around the loop gives every rotation by density. Writing W_k = J(exp(ikx)), Z = W_1 on a center, the first profile gives |Z| ≤ 1, thus equality by norm. The others give Re(Z̄^k W_k) ≥ 1, hence W_k = Z^k by the same norm argument.
4. Conditioning on constant color over a dense countable set in [0, t] defines the normalized stay-in-center semigroup S_t on each center i satisfying

       S_t Z^k = exp(−a_i λ_k t) Z^k,    1 ≤ k ≤ m.                       (1)

## 2. Two Toeplitz matrices and Carathéodory–Toeplitz uniqueness

Rescale time by a_i so the conditional phase increment U_t = Z_t / Z_0 satisfies g_k(t) = (1 − E[U_t^k])/t → λ_k for 0 ≤ k ≤ m (with λ_{−k} = λ_k). Define the finite positive measure ρ_t on the unit circle S¹ by dρ_t(u) = [(1 − Re u)/t] P(U_t ∈ du). Because u^j (1 − Re u) = u^j − (u^{j+1} + u^{j−1})/2,

    g_{j+1}(t) − 2 g_j(t) + g_{j−1}(t) = 2 ∫_{S¹} u^j dρ_t(u).            (2)

Passing to a weak limit ρ (after reflection averaging so ρ is conjugate-symmetric) gives ∫_{S¹} u^j dρ(u) = h_j = (λ_{j+1} − 2 λ_j + λ_{|j−1|})/2 for |j| < m, so the m × m Hermitian Toeplitz matrix T = (h_{|j−k|})_{0 ≤ j, k < m} is the moment matrix of ρ.

### Proof of (1): Realizability ⇔ T ≥ 0

If an equilibrium realization exists, T is the Gram matrix of {1, u, ..., u^{m−1}} in L²(ρ), hence T ≥ 0. Conversely, if T ≥ 0, Carathéodory–Toeplitz extension supplies a conjugate-symmetric positive measure ρ on S¹ with moments h_j (|j| < m). Pushing ρ forward under y = 1 − Re u to [0, 2] yields a probability measure β satisfying λ_k = ∫ p_k(y) dβ(y) where p_k(y) = [1 − T_k(1 − y)]/y (since p_{k+1} − 2 p_k + p_{k−1} = 2 T_k(1 − y) = 2 Re u^k and p_0 = 0, p_1 = 1). Realizing mass D = β{0} = ρ{1} as Brownian diffusion D ∂_x² and each point y > 0 as symmetric jumps ±arccos(1 − y) at rate β{y}/y builds a reversible realization with harmonic rates λ_1, ..., λ_m.

### Proof of (2): Singular T, forced diffusion, and the counterexample

Suppose T is singular, and let c ∈ ker(T) \ {0}. Then P(u) = sum_{j=0}^{m−1} c_j u^j satisfies ∫ |P(u)|² dρ(u) = c* T c = 0, forcing supp(ρ) to lie inside the at most m − 1 roots of P on S¹. By Vandermonde invertibility, ρ is uniquely determined by h_0, ..., h_{m−1} (and automatically conjugate-symmetric). Consequently, in every equilibrium realization, ρ_t → ρ weakly and essentially uniformly in the starting state (otherwise extracting a subsequence yields a distinct representing measure), giving lim_{t ↓ 0} g_k(t) = k λ₁ + ∫ [1 − u^k − k(1 − u)]/(1 − Re u) dρ(u). The integrand extends continuously with value k(k−1) at 1. Conjugate symmetry therefore gives D k² plus the jump contribution for **all** k ∈ Z. The uniform derivative gives the generator on each Fourier mode, fixing the entire finite-time phase law as circle Brownian motion of coefficient D = ρ{1} plus independent symmetric compound-Poisson jumps ρ(du)/(1 − Re u) on S¹ \ {1}.

Because a nonnegative atom D at u = 1 leaves T − D e_m e_m* as the moment matrix of ρ|_{S¹\{1}} ≥ 0, the maximal (and, for singular T, unique) diffusion mass is

    D = max { d ≥ 0 : T − d e_m e_m* ≥ 0 }.

Decomposing on im(T) ⊕ ker(T) via the Schur complement shows that D > 0 if and only if e_m ∈ im(T), in which case D = 1 / (e_m* T⁺ e_m). When D > 0, no pure-jump Dirichlet form (even with infinite total jump rate) can realize T, since its phase jump measure carries zero mass at u = 1. Conversely, when T is singular and e_m ∉ im(T) — for instance m = 2, λ = (0, 1, 0), giving T = [[1, −1], [−1, 1]] with e_2 ∈ ker(T) ⊥ im(T) — the unique measure is ρ = δ_{−1}, giving D = 0 and forcing pure antipodal jumps at rate 1/2.

### Proof of (3): Coexistence and non-Markov mixtures when T > 0

Let B be the (m + 1) × m adjacent-difference matrix with (B v)_0 = −v_0, (B v)_j = v_{j−1} − v_j (1 ≤ j < m), (B v)_m = v_{m−1}, whose columns span e_{m+1}^⊥. Direct expansion gives

    (B^T (−Λ) B)_{jk} = λ_{|j−k|+1} − 2 λ_{|j−k|} + λ_{||j−k|−1|} = 2 h_{|j−k|} = 2 T_{jk},

so B^T (−Λ) B = 2 T. When T > 0, the Schur complement of 2T inside c e_{m+1} e_{m+1}* − Λ is strictly positive for sufficiently large c, so pure-jump realizations (D = 0) exist alongside diffusive realizations (every D ∈ [0, 1/(e_m* T⁻¹ e_m)]). Any pure-jump realization and any maximal-D realization must differ at some harmonic k > m (otherwise all second differences agree and their circle measures ρ would coincide). Taking an equal-weight mixture of the two (coupling the choice reversibly inside a leaf so the overall process stays irreducible) preserves uniform phase marginality and all two-color probabilities, while the k-th phase multiplier satisfies

    (1/2)(e^{−2 a t} + e^{−2 b t}) − [(1/2)(e^{−a t} + e^{−b t})]² = (e^{−a t} − e^{−b t})² / 4 > 0,

violating the semigroup identity and hence phase-only Markovianity.

### Proof of (4): Minimum pure-jump rate c*

For any finite-rate pure-jump realization, the phase jump measure ν on S¹ \ {1} at a typical state has total mass c = ν(S¹ \ {1}) and satisfies ∫ (1 − u^k) dν(u) = λ_k for |k| ≤ m. Hence c − λ_{|j−k|} = ∫ u^{j−k} dν(u), so c e_{m+1} e_{m+1}* − Λ ≥ 0 is necessary. Conversely, whenever c e_{m+1} e_{m+1}* − Λ ≥ 0, Carathéodory–Toeplitz yields a symmetric jump measure ν of total mass c; at the infimum c*, c* e_{m+1} e_{m+1}* − Λ is singular and carries no atom at u = 1 (which would reduce c without affecting 1 − u^k), so c* = min { c : c e_{m+1} e_{m+1}* − Λ ≥ 0 } is attained uniquely. Summing the visible color-change rate 6/Z_0 and the four centers' mass share 4/(5 Z_0) times c* gives the global minimum stationary mean jump rate A* = [6 + (4/5) c*] / Z_0.
