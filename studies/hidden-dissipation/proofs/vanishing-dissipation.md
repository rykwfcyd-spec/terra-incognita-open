# Every finite machine dissipates, yet the dissipation can approach zero for one fixed two-letter record

2026-12-24 UTC. A stationary, irreducible, time-homogeneous continuous-time Markov chain with finitely many states is observed through two letters, one fixed letter per state. Time reversal does not rename states. For the generator Q, the stationary distribution π and the flows Fᵢⱼ=πᵢQᵢⱼ we use, with natural logarithms,

    σ(Q) = Σ_{i<j} (Fᵢⱼ−Fⱼᵢ) log(Fᵢⱼ/Fⱼᵢ).

A term is 0 if both directions are zero and infinite if only one is. Let P be the law of the observed path, and let Vₘ(P) be the infimum of σ over machines with at most m states that reproduce P exactly; the infimum of the empty set is infinite.

**Result.** For one fixed time-reversal symmetric two-letter law P, Vₘ(P)>0 for every finite m, Vₘ(P)<∞ for all sufficiently large m, and infₘ Vₘ(P)=0. The law P=Pα below is an example for any irrational α. For α=√2−1 in particular, Vₘ(P)≤C m⁻³. The largest exit rate of the machines used in the construction is at most 53, whatever the number of states. No limit on the rates is placed on the competitors when equilibrium is excluded.

This is a proposed construction for the existence question of type (iii) in [Section 6 of version 2 of Aznagulov](https://arxiv.org/pdf/2609.14623). For the particular renewal process Pq of that paper a positive infimum is already known. Here we build a different law, which carries information across changes of letter.

For the [earlier irrational rotation](../../rotation-states/proofs/rotation-dissipation.md) no finite machine existed at all. This time, imposing equilibrium, and only that, makes three hidden types exactly distinguishable. Following one type alone reveals an irrational rotation. Without equilibrium, some of the coordinates that predict the three types may take small negative values. All actual transition probabilities stay non-negative, and this difference is used to fit the rotation onto a finite circular grid.

## 1. First, a target with 52 letters

Connect four centres 0,1,2,3 in the order of a square, and attach 12 separate leaves to each centre. Each centre and each leaf is one observed letter. The hidden states within a centre have the following three types. The coordinates (p,z)∈ℝ³×ℂ in brackets are for calculation, and eⱼ is the standard basis of three dimensions.

- Type 1 has a point x on the unit circle: (e₁,exp(ix)).
- Types 2 and 3 are single points: (e₂,0), (e₃,0).

Let μ be the law that gives each type probability 1/3 and takes x uniform. Each leaf is a single point. Put θ=2πα, and let the angle from centre i to its neighbour j be θ₃₀=θ, θ₀₃=−θ, and 0 otherwise.

**Between centres.** Move to each neighbouring centre at rate 1. Choose the type on arrival with equal probabilities. From type 1 to type 1, add θᵢⱼ to the phase. From type 2 or 3 to type 1, draw a new uniform phase.

**To the leaves and back.** Let g be one of the six permutations of (0,1,3) and s be ±1; these pairs label the 12 leaves. Let a be the position of the zero of g. Let u(g) be 0,1,i (the imaginary unit) when g₁ is 0,1,3, respectively.

    b(p,z) = g·p + (s/2) Re(conj(u(g)) z).

The rate from a state of the centre to this leaf is b/16. Since b≥0, this is a rate, and the rates to the 12 leaves add up to 1. From a leaf the chain returns to its parent centre at rate 1, with density 3b/4 relative to μ. This is normalised because Eμ b=4/3. The total exit rate of a centre is 3. There are no moves within a letter.

Give each centre mass 1/8, distributed inside as μ, and each leaf mass 1/96. Then detailed balance holds. This follows directly from the fact that the reverse of a move with a rotation is the opposite rotation, and from the density of the return from the leaves. This equilibrium system with continuous states is used to define the target law.

### A small linear space that covers all observation times

Let V be the direct sum of the span of p₁,p₂,p₃,Re z,Im z on each centre and the constants on each leaf. Given the next centre or leaf, the rates and first moments are as follows.

- The rate to a neighbouring centre is 1, and the mean at arrival is (𝟙/3, exp(iθᵢⱼ) z/3). Here 𝟙 is the vector with all three components 1.
- The rate to a leaf is b/16, and the mean on return from it to the parent is (g/4, s u(g)/16).

The second complex mean holds because the average of exp(ix) Re(conj(u)exp(ix)) over uniform x is u/2. Hence V is invariant under the generator and the letter projections, and it contains the constants. The rate from each centre to each leaf can be extracted by differentiating words. Averages over the sign give all g·p, and differences between the signs give Re z and Im z, so the space spanned by the words is exactly V. A word is an alternating product of projections that specify the letter at given times and the semigroup over the times between them.

## 2. In equilibrium the three types cannot be hidden

Suppose that some finite equilibrium machine gives the same observations. Remove the states of zero mass. The semigroup and the projections are self-adjoint in the stationary inner product, so the inner product of two vectors obtained by applying future words to the constant is the observation probability for one word reversed in time and joined to the other. There is therefore an isometry from V into the stationary L² of the candidate that preserves the constants, the letter projections, the semigroup and its derivative, the generator. We use the same symbols for the image functions.

In a candidate state at any centre, Σpⱼ=1. The rate to each leaf is non-negative, so combining both signs gives g·p≥0 for all g. Here

    Σ pⱼ² ≤ 1,    with equality only for e₁,e₂,e₃.                   (1)

This is clear if all components are non-negative. If there is a negative component −r, the other two are both at least 3r, and since the sum is 1+r we get 0<r≤1/5. The sum of squares is then at most r²+(3r)²+(1−2r)²=1−4r+14r²<1.

By the isometry, the conditional mean of the sum of squares at a centre is 1. So (1) is an equality in every state, and the three types are recovered. If p=e₂ or e₃, then for the two g in which the corresponding component is 0, u(g) takes the values 1 and i. The rates for both signs of each are non-negative, so Re z=Im z=0.

**The rotation forced on the remaining type.** By the equation for p₁, the total rate from type 1 of i to type 1 of a neighbour j is 1/3. Let Tᵢⱼ be the row-stochastic matrix obtained by normalising the rates. Since z=0 on the other types, Tᵢⱼ zⱼ=exp(iθᵢⱼ) zᵢ. The set is finite, so start from a state with the largest |z| among the states of type 1 of all centres. By the isometry this maximum is positive. The triangle inequality is an equality, so at every destination in j, z is multiplied by exactly exp(iθᵢⱼ) and attains the maximum again. Going round the square requires a new, different value on each round. This contradicts finiteness.

The argument also works if the clock at each centre is changed by any positive factor, provided the rates out of that centre are divided by the same number. Candidates with motion inside a letter are excluded as well, because only the action of the generator on functions supported on other letters was used.

## 3. A finite machine out of equilibrium that keeps the law exactly

Let n≥21. Give type 1 of each centre n equally spaced phases xₖ=2πk/n. Besides the other two types, provide three auxiliary states with the coordinates

    hⱼ = (4𝟙−5eⱼ)/7,    (p,z)=(hⱼ,0) in the auxiliary state.

The j-th component of hⱼ is −1/7, but g·hⱼ≥1/7 for every g. The rates b/16 to the leaves can be used as they are. In what follows only coordinates become negative; the rates of moves do not.

With ε=‖nα‖ℤ the distance to the nearest integer, put

    δ=8ε/n²,       0<δ<1/100.

### To the neighbouring centres

For a move at rate 1, the distribution on arrival, in the order of the three original types and the three auxiliary states, is

    q = (1/3+δ, 1/3−9δ, 1/3−9δ, 15δ, δ, δ).

All entries are positive and add up to 1, and the mean of p is exactly 𝟙/3. If the move does not start from type 1, choose the phase of an arrival at type 1 uniformly. From type 1 to type 1, use a circulant stochastic matrix with the mean

    E[exp(ix_arrival) | x_start, 1→1] = exp(i(x_start+θᵢⱼ))/(1+3δ).

Multiplied by the probability of arriving at type 1, this gives exactly the target equation for z. Use the transpose on the reverse edge.

The geometry of a regular n-gon shows that this matrix exists. In the direction of the angle θ, the radius at which the side is met is

    ρ = cos(π/n) / cos((1−2ε)π/n).
    1/ρ−1 = 2 sin(επ/n) sin((1−ε)π/n) / cos(π/n)
            ≤ 2π² ε / (n² cos(π/n)) < 3δ.

So realise the radius ρ by a mixture of two adjacent vertices, and then mix in the uniform distribution to obtain the desired radius. On edges with angle 0, mix the same phase with the uniform distribution. The distribution of the relative displacement is the same for all starting phases, so the matrix is doubly stochastic.

### Returning from a leaf

The rate of return is 1. From a leaf with gₐ=0, give the auxiliary state a the probability 8δ and each of the other two δ. Give the three remaining types the total masses

    rⱼ = gⱼ/4 − 5δ 𝟙{j≠a}.

The auxiliary states contribute 0 to component a of p and 5δ to the others, so the mean on return remains g/4. For the mass of type 1, put m=s u(g)/16 and give phase k

    (r₁ + 2 Re(conj(m) exp(ixₖ))) / n.

If g₁=0, then m=r₁=0. Otherwise r₁−2|m|≥1/4−5δ−1/8>0. The uniform averages of the non-constant Fourier components of first and second order are zero, so the complex mean is exactly m. Every edge to a leaf has either both directions or neither.

### Stationarity and identity of the law

If the chain returns from a leaf chosen with equal probabilities, it is uniform within type 1, and the masses of the six kinds are

    r̄ = (1/3−10δ/3, 1/3−10δ/3, 1/3−10δ/3, 10δ/3, 10δ/3, 10δ/3).

Give each centre mass 1/8, distributed inside as ν=(2q+r̄)/3 with uniform phases in type 1, and each leaf mass 1/96. At a centre the mean of p is 𝟙/3 and the mean of z is 0, so each leaf receives the flow it needs. The inflow to a centre is q/8 from each of two directions and r̄/8 in total from the leaves, which equals the outflow. Any type can be reached from any centre, and each leaf is connected in both directions, so the finite machine is irreducible.

Let J be the map that evaluates a function in V at the coordinates of this machine. The rates and first moments are those of Section 1, so with B the matrix of the generator on V for the target,

    QJ=JB,    E_letter J=J E_letter,    J1=1,    πJ=stationary mean of the target.

Hence exp(tQ)J=J exp(tB). The probabilities agree for letter sequences of any length and any time differences. In both systems paths are right-continuous with finitely many jumps in finite time, so the path laws agree as well. J need not be an isometry.

### Dissipation

The total flow on edges that touch an auxiliary state is O(δ). The ratio of the flows in the two directions has positive upper and lower bounds that do not depend on n. Between centres it is enough to compare the stationary mass of each state with the arrival distribution q; for the leaves use g·hⱼ≥1/7 and the return probabilities δ or 8δ. If both ends are auxiliary states, both directions are constant multiples of δ².

On the other edges, apart from those with zero flow in both directions, the ratio is 1+O(δ). Between states of type 1 the reverse edge uses the transpose, so the flows are exactly equal, and no problem of dividing by small matrix entries arises. On the edges to the leaves, the difference from the balance at δ=0 is O(δ/n) per state for type 1 and O(δ) for the others. The non-zero reference flows are at least c/n and c, respectively. So the dissipation of the other edges adds up to O(δ²), and the total is σ≤Cδ.

## 4. The same exclusion with two letters only

Number the original letters v=0,…,51, for each centre first the centre and then its 12 leaves. Let Rᵥ be the original exit rate (3 for centres, 1 for leaves), and put

    dᵥ=2+v,     aᵥ=dᵥ/(2Rᵥ).

Apply the following operations to the continuous target and to every finite machine alike.

- In every original state of letter v, multiply the rates by aᵥ. Attach to each state a waiting place of its own; move there at rate dᵥ/2 and return to the original state at rate 1. The total exit rate is dᵥ for the original state and 1 for the waiting place.
- Colour the centres of the square alternately A,B, and give each leaf the colour different from its parent. Give each waiting place the colour different from its original state. Every move then changes the colour. The observer sees only this colour.

Write π for the original stationary mass of a state. Giving mass π/aᵥ to the original state and πRᵥ to its waiting place, and dividing everything by a common Z, makes the new system stationary. Z depends only on the marginal distribution of the original letters and on Rᵥ,dᵥ. The flows to and from the waiting places are balanced, and all other flows are 1/Z times the earlier ones. The dissipation is therefore also multiplied by 1/Z. Applying J to both summands of the direct sum that includes the waiting places preserves the relations for the generator and the agreement of the means. The two-letter target law Pα is the same for all n. We now have an equilibrium realisation with continuous states and finite realisations with 8(n+17) states.

### A device that forces the hidden letters on an equilibrium candidate

Let V⊕V be the finite-dimensional space for computations with the two-letter target, G its generator, and Eₐ the colour projections. We use combinations of colour words with non-negative coefficients and limits in this space.

    F = Σ_{a≠b} Eₐ G E_b,     L = G−F.

F is the limit of short-time transitions between different colours divided by the time. exp(tL) is obtained by requiring equal colours at all successive times and refining the subdivision; it is the limit of [Σₐ Eₐ exp(tG/k) Eₐ]ᵏ. For the target, L is the scalar −dᵥ on each original letter and −1 on the waiting places, so

    K = lim_{t→∞} exp(t) exp(tL)

keeps only the waiting places. K F exp(tL) F K goes from a waiting place to its parent, stays there, and returns to the original waiting place. On the waiting places for letter v it is (dᵥ/2) exp(−dᵥt) times the identity. For t=1/dᵤ, d exp(−d/dᵤ) has its unique maximum at d=dᵤ. Dividing by the largest factor and taking the limit of powers gives the projection Kᵤ onto the waiting places of u. Therefore

    Πᵤ = (2/dᵤ) F Kᵤ F

is the projection onto the original letter u. All of these are limits of non-negative words.

This extracts from the constants the indicator functions of each original letter and of its waiting places. The operation Π_centre F Π_leaf between a centre and a leaf gives b, and F carries it to the waiting places as well. So the space spanned by the two-letter words is all of V⊕V. The linear span of the non-negative local functions named in this paragraph is already enough.

If there were a finite equilibrium candidate, the isometry of Section 2 would be available. Each function made from the constant by the non-negative words above is non-negative on the candidate as well. There is no need to take the limit of the projections on the whole space of the candidate; it is enough to transfer the convergence of the vectors obtained from the constant by the isometry. The images of the indicator functions of the original letters and the waiting places are mutually orthogonal non-negative functions with sum 1. They are therefore indicator functions of an actual partition. Each non-negative local function is orthogonal to the indicator functions of all other classes, so it is supported on the right class. Taking linear spans, the same holds for p and z.

Dividing by aᵥ the action of the generator on functions supported on other original letters therefore restores all relations for rates and means of Section 2. The recovery of the three types and the contradiction from the rotation hold as before, and there is no finite equilibrium candidate. The candidate itself may have unobserved jumps, structure unrelated to waiting places, and any rates.

## 5. A positive lower bound for every fixed number of states

For a finite candidate, σ=0 is equivalent to detailed balance. This alone does not show that the infimum for fixed m is positive. Here we can use [Theorems A and B of version 2 of Aznagulov](https://arxiv.org/pdf/2609.14623), by which the infimum is attained for a fixed number of states. Pα can be generated by a finite irreducible machine, so it is stationary and ergodic, and it satisfies the assumption of finitely many letters and right-continuous paths with left limits. So if Vₘ is finite, it is attained and must be positive. The infimum over all m is 0 by Sections 3 and 4.

For α=√2−1, ‖nα‖ℤ≥c/n follows from the difference of integer squares. For any large N, the pigeonhole principle gives 1≤n≤N with ‖nα‖ℤ≤1/N, and then n≥cN. Taking N=⌊m/8⌋−17 and the δ above gives Vₘ≤C m⁻³. We do not claim a lower bound with the same power for all angles. For angles with very good rational approximations, the dissipation can be made much smaller along the corresponding subsequence.

## Reproducing the calculation

The [implementation](../vanishing_dissipation.py) runs on Python and NumPy. From the root of the repository, run `python -B -X utf8 studies/hidden-dissipation/vanishing_dissipation.py`. It builds the generator and the matrix of coordinates separately and checks the signs of the rates, that flows exist in both directions, stationarity, agreement of the colours, QJ=JB, and the relation between the change of clock and the dissipation. For the two-letter machines with α=√2−1 it prints the following.

- n=29, 368 states: σ=0.000511992577.
- n=70, 696 states: σ=0.0000363628865.
- n=169, 1,488 states: σ=0.00000258389484.

The largest absolute residual for row sums, stationarity and the relations of the generator is at most 2×10⁻¹⁴. The numerical experiment serves to detect discrepancies between the implementation and the formulas. Irrationality, the exclusion of infinitely many candidates and exactness at all times rest on the proof above.

## Prior work and assessment

- [Aznagulov](https://arxiv.org/abs/2609.14623) shows attainment for fixed dimension, optimisation with a price per state, and a positive lower bound on dissipation for a renewal example, and asks in Section 6 whether nonattainment occurs. The difference here is a construction in which the infimum is not attained by finitely many states while one law stays fixed.
- [Dobrynin and Stroujkova](https://arxiv.org/abs/2611.24898) derive a positive lower bound on dissipation from correlated dwell times of two letters. [Petkov](https://hexagonmath.org/2611.00658v1) distinguishes complete positivity of reflected observations from equilibrium dynamics and gives an example that finitely many statistics separate from all equilibrium realisations. Here there is an equilibrium realisation with continuous states, and even finite equilibrium laws come arbitrarily close. For example, approximate θ by a rational rotation and use the same procedure with an equally spaced grid that closes after one round.
- The rotation, the selection by positivity and the isometry in equilibrium come from the [earlier family of two-letter rotations](../../rotation-states/proofs/rotation-memory.md). The key here is the combination of six linear constraints that force equality in equilibrium, negative predictive coordinates that preserve all probabilities, and waiting places that force the classes even with two letters.

That n³σ is nearly constant in the numerical examples does not show that this order is optimal against all competing machines. In fact, the [next note](dissipation-scale.md) shows that Θ(m⁻⁶) is optimal for the same target.

An [anonymous unrefereed preprint](https://zenodo.org/records/23721621) (2026-10-28) shows that finite machines do not reach the infimum in a minimisation that fixes only the entry rate, the mean dwell time and the density at the start. Nonattainment as such therefore does not appear here for the first time. The difference is that this note fixes the entire path law.
