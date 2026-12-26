# The least dissipation of machines that reproduce the same two-letter path can fall as the sixth power of the number of states

2026-12-24 UTC. Without changing the [two-letter law Pα of the previous note](vanishing-dissipation.md) in any way, we determine the trade-off between dissipation and the number of states for finite machines. Observations are stationary, and the path law must agree exactly at all times. σ is the entropy production per unit time, and Vₘ is the infimum of σ over at most m states. The constants below may depend on the fixed target. They do not depend on the rates, the masses of states or the wiring of the competing machines.

## Result

For an irrational number α, let Nα(s) be the least number of states of a finite machine with σ≤s. As s↓0,

    Nα(s) = Θ(Aα(√s)),    Aα(t) = min{n≥3 : ‖nα‖ℤ ≤ t n²}.

‖x‖ℤ is the distance to the nearest integer. For α=√2−1 in particular, and in general whenever there is a b>0 with ‖nα‖ℤ≥b/n for all positive integers n,

    Vₘ = Θ(m⁻⁶),      Nα(s) = Θ(s^(−1/6)).

With a price κ per state, as κ↓0 the least total cost infₘ(Vₘ+κm) is Θ(κ^(6/7)), and the optimal number of states is Θ(κ^(−1/7)). These orders determine, for a concrete path law, the effect of a price that [Section 6 of Aznagulov](https://arxiv.org/pdf/2609.14623) discusses in general form.

The previous note added auxiliary states whose mass was proportional to the slack δ needed to put the rotation on a grid. The ratio of the probability flows through them did not approach 1, and the cost was O(δ). Here we create, between states of constant positive mass, an imbalance that appears in no observation of any length, and so lower the cost to O(δ²). For the lower bound we go the other way and recover the rotation that the observer cannot see from a machine that dissipates little.

## 1. Finite machines that give the upper bound

Use the four centres, the 12 leaves of each, the waiting places for two colours and all the clocks of Sections 1 and 4 of the previous note. Only the inside of the centres and the moves between centres change. Let c=1/3, n≥21 and δ=8‖nα‖ℤ/n².

Give each centre the following states. The masses are normalised within the centre. p is the standard basis vector of the type.

- Sign + of type 1 has n equally spaced phases and z=√2 exp(ix). They share the total mass 1/6 equally.
- Sign − of type 1 is one point with z=0 and mass 1/6.
- Type 2 consists of two points with signs ±, both with z=0 and mass 1/6 each.
- Type 3 is one point with z=0 and mass 1/3.

Call this distribution ν. The first and second moments of p,z are the same as for μ in the target. Write pⱼ for the indicator function of type j at the centre, and for j=1,2 let Dⱼ be the sign within type j. On other types Dⱼ=0. Add the function

    A = D₁+2D₂.

Under ν, A is orthogonal to the constants and to all components of p,z. The rates b/16 to the leaves stay as in the previous note; they are non-negative also where |z|=√2. From a leaf, return with density 3b/4 relative to ν. This preserves detailed balance with the leaves and the target means on return, and the mean of A on return is 0.

### Moves between centres

Move to each neighbour at rate 1. For the row-stochastic matrix T of a move, define the probability tⱼ of the type on arrival and the mean sⱼ of the sign on arrival as functions of the starting state:

    t₁ = c+δA,    t₂ = c−δA,    t₃ = c,
    s₁ = c(D₁−D₂/2)+δ(p₁−p₂),    s₂ = −s₁/2.

The probability of sign ± of type j is (tⱼ±sⱼ)/2. From type 1 to type 1 only equal signs are possible; all other combinations of type and sign are allowed. Indeed, when the move starts from type 2, |s₁|≤c/2+δ and t₁≥c−2δ. From every start |s₂|≤(c+δ)/2 and t₂≥c−2δ. Since δ<1/100, the probabilities of the allowed combinations have a uniform positive lower bound.

From + of type 1 to + of type 1, use the circulant matrix of the [regular polygon in Section 3 of the previous note](vanishing-dissipation.md), which multiplies the mean of the complex phase by exp(iθᵢⱼ)/(1+3δ). Use the transpose in reverse. On arrival at + of type 1 from anywhere else, take a uniform phase. Under ν the mean of tⱼ is c and that of sⱼ is 0, and uniformity of the phase is preserved. So each T preserves ν.

### Why the record is the same at all times

Pulling functions back from a neighbouring centre to the starting centre gives

    T p₁=c+δA,    T p₂=c−δA,    T p₃=c,
    T z=c exp(iθᵢⱼ) z,    T A=0.

The last equation is just s₁+2s₂=0. The equation for the complex mean follows from (c+δ)/(1+3δ)=c.

The space spanned by the functions A of the centres is invariant under the letter projections and the generator. Pulled back to another centre or to a leaf, A gives zero, and the diagonal part at the centre itself multiplies it by −3. On the quotient by this space, the generator and all letter projections therefore act as for the target of the previous note. The stationary mean annihilates A. Starting from the constants, observation probabilities do not change however many evolutions and projections are applied. After the waiting places are attached, divide by A and its copy on the waiting places; the argument is the same.

The individual edges between + states of type 1, the edges between − states of type 1, and the edges to the leaves are balanced. On the other edges, the flows between types and signs are symmetric at δ=0. For example, the move from sign r of type 1 to sign t of type 2 and its reverse both have probability c(1−rt/2)/2. The ratio of the two directions is 1+O(δ) because of δ, and the factor for the equal division into phases cancels. The total flow is bounded, so σ=O(δ²). The moves to the waiting places are balanced, and the change of clock only contributes the constant factor 1/Z of the previous note. The number of states is 8(n+16). Irreducibility follows because type 3 can always be used on the way.

For n=Aα(√s) we have δ≤8√s. Replacing n by kn for a sufficiently large fixed integer k reduces δ at least by the factor 1/k, because ‖knα‖ℤ≤k‖nα‖ℤ. This gives σ≤s and the upper bound.

## 2. Preparing the lower bound: symmetrising the hidden motion

Take any finite machine that agrees with Pα exactly and has σ≤s. π is the hidden stationary mass. Remove states of mass 0. From here on write η=√s. The space for computations with the two-letter target is V⊕V of the previous note, with the stationary inner product of the continuous states. Functions on the candidate are measured in ℓᵖ(π), and Oₚ(η) denotes errors in that norm.

Let Q† be the stationary reversed generator of the candidate. Use the matrix G whose diagonal is that of Q and whose off-diagonal entries are

    Gₓᵧ = √(Qₓᵧ Q†ₓᵧ).

It is self-adjoint with non-positive row sums and represents a chain that may be killed. Split it as G=L+F, with L the part between equal observed colours and F the part between different ones. For the equilibrium system of the target, use the generator as it is, and mark the corresponding quantities with the index 0.

On stationary paths of length t, the weight of G is the geometric mean of the forward and backward weights of the hidden path: the exit rates agree in both directions, and each jump contributes the square root above. The observations are time-symmetric, so by the Cauchy–Schwarz inequality the mass of G on any observed event is at most that of the target. Over all paths the difference is at most st/2. Indeed, the expected log-likelihood ratio of the two directions is tσ, and by Jensen's inequality the total mass of the geometric mean is at least exp(−tσ/2). This argument allows errors to be estimated without fixing the hidden jump rates.

Apply words made of colour projections and evolutions over fixed times to the constant, and choose a basis of the target space among the results. Include the constant itself. Let J be the linear extension of the map that evaluates the corresponding words with G. The proof in the previous note shows that such a basis exists. From this section on, J is constructed for an arbitrary candidate and is different from the coordinate map of the machines in the upper bound. For fixed vectors v,w,

    J1=1,    ‖Jv‖∞≤Cᵥ,    ⟨Jv,Jw⟩π=⟨v,w⟩₀+O(s).            (1)

This follows from the inner products of joined basis words and the error for observed events. The constant Cᵥ does not depend on the candidate.

### Operators that do not require approximating the rates themselves

For a>0 use

    Rₐ=(aI−L)⁻¹,    Tₐ=Rₐ F Rₐ,    U=exp(I+L).

exp(tL) corresponds to intervals without a change of colour. Rₐ is its integral against exp(−at). Tₐ is the integral, with the same weights, over intervals with exactly one change of colour, as one sees by integrating separately over the times before and after the change. These operators are non-negative and self-adjoint. The row sums of Rₐ,Tₐ are at most 1/a. They are therefore uniformly bounded on ℓ¹,ℓ²,ℓ∞. For fixed t, exp(tL) and U are bounded in the same way.

For a product W of a fixed number of these operators and its counterpart W₀ for the target,

    WJv = J W₀v + O₂(η).                                    (2)

Expand the squared norm of the difference. Every term is an inner product of joined fixed words and the interval conditions above. Their values for the target add up to 0, and each term has error O(s). The integrated times carry exponential weights, and the first moments of the joined interval lengths are finite.

(2) also holds for R₀,T₀ at a=0. In this paragraph the index 0 denotes the integration parameter. For the candidate, ⟨1,exp(tL)1⟩π is at most the probability of no change for the target, which is at most exp(−t). The largest eigenvalue of the self-adjoint L is therefore at most −1, because the top eigenspace of the non-negative exp(tL) contains a non-zero non-negative vector, which is not orthogonal to the constants. Hence ‖R₀‖₂≤1. Use the identities

    R₀=Rₐ(I−aRₐ)⁻¹,    T₀=(I+aR₀) Tₐ (I+aR₀).

In both systems the inverse matrix has ℓ² norm at most 1+a, so applying the formula for a difference of inverses on both sides of J gives (2). ℓ¹ and ℓ∞ norms at a=0 are not needed.

## 3. Extracting the unobserved classes with small error

Let oᵥ,hᵥ be the indicator functions, for the target, of the original letter v and of its waiting places. Put o=Σoᵥ, h=Σhᵥ. For the target, U multiplies by 1 on the waiting places and by βᵥ=exp(1−dᵥ)<1 on the original letter v. We may not assume that J preserves positivity for the candidate. The aim of this section is to replace Joᵥ,Jhᵥ by indicator functions of actual sets with ℓ¹ error O(η).

### All waiting places together

Let f=Jh and let ξ=max(−f,0) be its negative part. By (2), Uf=f+O₂(η). U is non-negative, so Uξ≥ξ−|Uf−f| holds componentwise. Iterate up to a fixed integer k, take the inner product with the constant and use self-adjointness:

    ⟨ξ,Uᵏ1⟩π ≥ ‖ξ‖₁ − Cₖη.
    Uᵏ1 = f + Σ βᵥᵏ Joᵥ + O₂(η).

By the uniform bound in (1), there is a fixed k for which the supremum norm of the sum is at most 1/2. Since ξf≤0, ‖ξ‖₁=O(η). We do not require the mean square of ξ to be small to the same order.

T₀, with integration parameter 0, maps h to o/2 for the target, because the rate dᵥ/2 of jumps to the waiting place is divided by dᵥ and by 1 in the two integrals. T₀ is non-negative, and by (2) T₀1 is the sum of a uniformly bounded function and O₂(η). Therefore

    ‖T₀ξ‖₁=⟨T₀1,ξ⟩π ≤ C‖ξ‖₁+Cη‖ξ‖₂=O(η).

By (2), Jo=2T₀f+O₂(η), so the negative part of Jo is also O(η) in ℓ¹. We have Jo+Jh=1 and ⟨Jo,Jh⟩π=O(s), and both are uniformly bounded. With S={Jh≥1/2} and O its complement,

    Jh=1_S+O₁(η),     Jo=1_O+O₁(η).                         (3)

Indeed, outside the interval [0,1] the distance is bounded by the sum of the negative parts, and inside it the distance to the nearer end is at most 2f(1−f).

### Putting the functions of each class on the right side

Take any fixed function y supported on the waiting places for the target. For b=|Jy|, (2) gives Ub≥b−|UJy−Jy|. We show that b has little mass on the side of the original letters.

    lₖ=⟨b,Uᵏ1_O⟩π ≥ 0,      lₖ₊₁≥lₖ−Cₖη.
    lₖ=Σᵥ βᵥᵏ cᵥ+Oₖ(η),    cᵥ=⟨b,Joᵥ⟩π.

The first line uses self-adjointness; the second uses (2), (3) and boundedness on ℓ¹ for fixed k. If these relations hold for each fixed k, all cᵥ are O(η). Otherwise take a sequence along which the norm of the vector of coefficients becomes an infinite multiple of η, divide by that norm and pass to a limit on the unit sphere. The limiting sum of exponentials is non-negative and non-decreasing for all k, but it converges to 0 because every βᵥ<1. So it is identically 0. The βᵥ are distinct, so the Vandermonde matrix of the first 52 equations is invertible, which contradicts that the limit is a unit vector. In particular l₀=O(η). Hence

    ‖1_O Jy‖₁=O(η).                                          (4)

From here on take a=100 and write T=Tₐ. For the target, T pulls functions back from each waiting place to the corresponding original state with a fixed non-zero factor. So any fixed function x supported on the original states can be made from some function y on the waiting places. Since T is non-negative, (2) and (3) give

    ‖1_S Jx‖₁ ≤ ⟨T1_S,|Jy|⟩π + O(η)
              = Σᵥ wᵥ cᵥ + O(η) = O(η).                     (5)

wᵥ=dᵥ/[2(a+dᵥ)(a+1)] is the factor with which T maps hᵥ to oᵥ for the target. Here T is bounded on ℓ¹. This establishes (4) and (5).

### Separating the 52 classes

Write P_S for multiplication by 1_S. For positive t use

    W(t)=P_S T exp(tL) T P_S.

It is non-negative and self-adjoint, with uniformly bounded ℓ¹ and ℓ∞ norms. (4) and (5) say that on the image of J, P_S can stand in for the target's projection onto the waiting places with ℓ¹ error O(η). By (2) and a telescoping sum, W(t) and any fixed number of its powers can therefore be transferred from the target with the same accuracy.

For the target the original states drop out, and the factor on each waiting place is

    bᵥ(t) = dᵥ exp(−dᵥ t) / [2(a+1)²(a+dᵥ)²].

Choose u and put t=1/dᵤ−2/(a+dᵤ)>0. Then u is the unique maximum, because the second derivative of log d−2 log(a+d) is negative for d from 2 to 53. With M the operator W(t) divided by bᵤ(t),

    M Jhᵤ=Jhᵤ+O₁(η),
    Mᵏ1=Jhᵤ+Σ_{v≠u}(bᵥ/bᵤ)ᵏ Jhᵥ+O₁(η)     (fixed k≥1).

As for all waiting places together, ξ=(Jhᵤ)⁻ satisfies Mξ≥ξ−|MJhᵤ−Jhᵤ|. Choose a fixed k for which the supremum norm of the sum of the other terms is at most 1/2, and estimate ⟨ξ,Mᵏ1⟩π from both sides. This gives ‖ξ‖₁=O(η). One application of T shows that the negative part of Joᵤ is O₁(η) as well.

The functions Joᵥ,Jhᵥ obtained in this way add up to 1, and the inner product of two different ones is O(s). They are uniformly bounded and their negative parts have ℓ¹ norm O(η), so the integrals of products of positive parts are O(η). In each state the largest component is at least 1/104. Assign the state to that component; the integrals of the other positive components then add up to O(η). So the functions can be replaced by an actual partition with ℓ¹ error O(η). Write Cᵥ for the set of the original letter v.

## 4. Recovering the three types

Consider the 12 functions b of an original centre i, extended by 0 outside the centre. Applying the target's T to the indicator function of the corresponding original leaf and restricting to the original states gives a positive constant multiple of b. By (2), (4), (5) and the non-negativity in the previous section, the negative part of Jb is O₁(η). By (1) and the replacement of the classes, its inner product with the indicator functions of all other classes is O(η). So Jb is O₁(η) outside Cᵢ. The images of p,z, which are linear combinations, satisfy the same estimate outside Cᵢ.

On Cᵢ put Pⱼ=Jpⱼ, Z=Jz. The error

    r = |ΣPⱼ−1| + Σ_{g,s} (g·P+(s/2) Re(conj(u(g)) Z))⁻

is O(η) in ℓ¹. P′=(P+r𝟙)/(ΣPⱼ+3r) has a denominator of at least 1, sum 1, g·P′≥0 and ‖P−P′‖≤Cr. The quantitative version of (1) in the previous note is

    1−‖P′‖² ≥ (1/6) minⱼ ‖P′−eⱼ‖₁.                         (6)

If P′ is non-negative, the sum of squares is at most the largest component. If there is a negative component −l, let the other two be v≤w; then v≥3l and w≥(1+l)/2. The left side is 2(vw−l(1+l))≥v/3, and the right side is v/3.

By (1), the integral of ΣPⱼ² over Cᵢ is π(Cᵢ)+O(η). Indeed the sum of squares is oᵢ for the target, and the error outside the class is controlled by uniform boundedness and the ℓ¹ estimate. The same holds with P′, so by (6) the ℓ¹ error of rounding to the nearest vertex is O(η). Let Dᵢ be the set assigned to type 1. Then

    Jp₁=1_{Dᵢ}+O₁(η),     Jz=1_{Dᵢ} Z+O₁(η).                (7)

For the second relation, on the other types use both signs of each of the two g whose corresponding component is zero; they bound |Re Z| and |Im Z| by a constant multiple of r and the rounding error. The mass of Dᵢ is at least a positive constant. With νᵢ the distribution conditioned on Dᵢ, ‖Z‖∞≤C and E_{νᵢ}|Z|²=1+O(η).

## 5. From the rotation to the number of states

Let i,j be neighbouring centres in the order of the square, and let Zᵢ be the Z of Section 4 on Dᵢ. Let Tᵢⱼ be the block of T with rows Dᵢ and columns Dⱼ. With the clock factors aᵢ of the previous note, put

    bᵢⱼ = aᵢ / [3(a+dᵢ)(a+dⱼ)].

For the target, T integrates over the dwell times before and after a single change of colour. So by (2) and (7), on Dᵢ,

    Tᵢⱼ 1 = bᵢⱼ + O₁(η),
    Tᵢⱼ Zⱼ = bᵢⱼ exp(iθᵢⱼ) Zᵢ + O₁(η).

The same holds in the reverse direction. The candidate's T is symmetric with respect to π, so π(Dᵢ)bᵢⱼ=π(Dⱼ)bⱼᵢ+O(η). The row and column sums of the non-negative matrix

    Γ(x,y) = νᵢ(x) Tᵢⱼ(x,y) / bᵢⱼ

therefore agree with νᵢ,νⱼ, respectively, up to an ℓ¹ error O(η). Scale down the rows that are too large, then the columns that are too large. Add the product of the two missing marginals divided by the common missing total. If they already agree, do nothing. The mass moved is O(η), and the result is an exact coupling. Z is bounded, so the row-stochastic matrix Pᵢⱼ obtained by dividing the rows by νᵢ(x) still satisfies

    ‖Pᵢⱼ Zⱼ − exp(iθᵢⱼ) Zᵢ‖₁,νᵢ ≤ Cη.

The product P of the four has the stationary distribution ν₀. Let f=Z₀. Contraction of conditional means in ℓ¹ and a telescoping sum give, for any integer q≥1,

    |⟨f,Pᑫ f⟩ν₀ / ‖f‖²₂,ν₀ − exp(iqθ)| ≤ C q η.             (8)

### The constraint from rational approximation

If the total number of states is m, the ratio w of inner products in (8) satisfies

    |Im w| tan(π/m) ≤ 1−Re w.

This is the [constraint on angles for flows along cycles](../../fourteen-causes/proofs/unbounded-memory.md). Split the stationary flow ν₀(x)Pᑫ(x,y) into simple directed cycles of length at most m. Expand the function on each cycle in a Fourier series. The inner product after one step is then a non-negative combination of roots of unity for that length, and the sum of the same coefficients is the squared norm. Combining all cycles gives the inequality. That m≥3 is clear from the rank of the target.

By the pigeonhole principle there is a q with 1≤q≤4m and φ=2π‖qα‖ℤ≤π/(2m). The point exp(iqθ) on the unit circle violates the constraint by sin φ [tan(π/m)−tan(φ/2)]≥c′φ/m. So (8) gives

    ‖qα‖ℤ ≤ C m q η.

Let q′ be the smallest integer multiple of q that is at least m. Then m≤q′≤4m and ‖q′α‖ℤ≤C q′²η. A further fixed integer multiple absorbs C and gives Aα(η)≤C′m. This proves the lower bound. Large hidden transition rates of arbitrary candidates are allowed without larger constants because Section 2 integrates over intervals with a known number of colour changes and Section 3 uses only a fixed number of powers.

### Powers and prices

If ‖qα‖ℤ≥b/q, the definition gives Aα(t)≥(b/t)^(1/3). By the pigeonhole principle choose q with q≤N and ‖qα‖ℤ≤1/N; then q≥bN, and taking N to be a sufficiently large constant multiple of t^(−1/3) gives the upper bound as well. Reading the two constraints on Nα and Vₘ in reverse gives the orders stated at the beginning. In particular, the positive lower bound for each fixed m also follows without the external theorem on attainment in fixed dimension.

The upper bound with a price is obtained by taking m to be an integer close to κ^(−1/7). For m sufficiently smaller than this, the dissipation term alone exceeds the upper bound; for m sufficiently larger, the price term alone does. The optimal m therefore lies within constant multiples of it, and within that range the price term alone gives the lower bound stated at the beginning. To say that a machine attains the infimum for each finite m, use [Theorems A and B of Aznagulov](https://arxiv.org/abs/2609.14623).

## Calculation, precedents and limits

The [implementation](../dissipation_scale.py) uses the regular polygon and the two-letter construction of the previous note. From the root of the repository, run `python -B -X utf8 studies/hidden-dissipation/dissipation_scale.py`. Examples for α=√2−1:

- n=29, 360 states: σ=8.85863449×10⁻⁸, n⁶σ=52.69322.
- n=70, 688 states: σ=4.47728862×10⁻¹⁰, n⁶σ=52.67485.
- n=169, 1,480 states: σ=2.26104425×10⁻¹², n⁶σ=52.67800.

The action of the generator is computed in six coordinates including A. The column of A does not enter the other coordinates, and the stationary mean annihilates A. The largest absolute residual for row sums, stationarity and the relations of the generator is at most 2×10⁻¹⁴. These are values for one construction that gives the upper bound. The best constant in the lower bound and the limiting coefficient of optimal machines are not determined.

The literature is the same as in the [previous note](vanishing-dissipation.md). The geometric mean of forward and backward paths and the inner products of words come from the [earlier argument on stationary entropy](../../rotation-states/proofs/rotation-entropy.md); the correction of couplings and the rational approximation come from the [lower bound for sampling intervals](../../rotation-states/proofs/rotation-sampling-bound.md). The contributions proposed here are the quadratic cost obtained from a direction A that disappears from the observations, the quantitative recovery of the classes from intervals with one change of colour, and, by combining them, matching orders over all finite machines.
