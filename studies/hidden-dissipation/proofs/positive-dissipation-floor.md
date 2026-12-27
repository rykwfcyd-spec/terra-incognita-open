# A time-symmetric record with a positive infimum and no best finite machine

2026-12-24 UTC. We add one letter H to the [two-letter example](dissipation-scale.md). The distribution of the record does not change when it is played backwards. For any 0<ρ<1 and any irrational α, the least dissipation of the resulting three-letter law satisfies

    V∞ = infₘ Vₘ = 2ρ artanh ρ > 0,       Vₘ > V∞ for every finite m.

Moreover Vₘ−V∞=Θ(m⁻⁶) for α=√2−1. For a general irrational number, the least number of states that brings the excess to s or below is Θ(Aα(√s)), as in the previous note. For ρ=1/2, for example, the infimum is (log 3)/2. The relative entropy between the observed record and its reversal is 0.

This is a proposed construction for type (ii) in [Section 6 of Aznagulov](https://arxiv.org/pdf/2609.14623). A positive infimum does not require adding an independent component that shows the direction of time in the observations. We give lower bounds for the cost that entering and leaving H requires and for the cost of the hidden motion between visits to H, using different edges of the same machine.

## 1. Construction of the law

Write the colours of the two-letter law Pα from the [first note](vanishing-dissipation.md) as ±1, with stationary probabilities p₊,p₋. Let X be any stationary realisation of Pα, μ its stationary distribution, and b(x) the colour of state x.

    λ_b = 1/(2p_b).

In the two-letter target, an original state and its waiting place always have different colours, and the ratio of their masses is dᵥ/2∈[1,53/2]. Hence each p_b≥2/55 and Λ=max λ_b≤55/4.

Keep the rates within X and add two states Hτ (τ=±1) that show the letter H. Between them and X use the following rates. If X is continuous, the second line is a measure of rates.

    x → Hτ     λ_{b(x)} (1+ρτ b(x))/2,
    Hτ → dx    λ_{b(x)} (1−ρτ b(x)) μ(dx).

There are no moves between the H states. Since ∫λ_b dμ=1 and ∫bλ_b dμ=0, the exit rate of Hτ is 1. The stationary masses are μ/2 on X and 1/4 on each Hτ. At each x the total inflow from the two H states equals the total outflow to them. If X is finite, every edge is allowed in both directions, and the enlarged machine is irreducible (use a realisation with finite dissipation).

**The observed law does not depend on the choice of X.** The weight of a path that stays in X is that of the original stationary record multiplied by exp(−∫λ_b dt). Entering and leaving H contributes factors that depend only on the colours at the two ends and on τ, and after leaving H the path restarts from the stationary distribution conditioned on that colour. Take the product over the intervals that occur in a fixed time, sum over τ and integrate over the switching times. This gives all observation probabilities, and they depend only on Pα. If the equilibrium realisation with continuous states is used for X, stationary time reversal gives the machine with H₊ and H₋ exchanged. Both show the same letter, so the observed law is time-reversal symmetric. In the definition of dissipation all states are held fixed under time reversal.

H is visited r=1/2 times per unit time. Let B and C be the colours just before and just after a stationary visit. Given τ they are independent with means ρτ and −ρτ, so

    E[BC] = −ρ².                                              (1)

The forward and backward flows on each edge at the boundary of H are a common factor times 1±ρτ b. The dissipation of the constructed finite machine is therefore

    2ρ artanh ρ + σ(X)/2.                                    (2)

The [machines of the previous note](dissipation-scale.md) give the claimed upper bound.

## 2. The cost required on the boundary edges of H alone

Take any finite candidate that produces the same observations. From here on, X denotes all states of the candidate with letters ±1. Neither the number of hidden states of H nor the motion inside H is restricted. With the stationary flows, put for each edge e between x∈X and h∈H

    aₑ=F_{xh},   bₑ=F_{hx},   mₑ=(aₑ+bₑ)/2,   dₑ=(aₑ−bₑ)/(aₑ+bₑ).

Omit edges with zero flow in both directions; if the dissipation is infinite, the bound is trivial. Then Σmₑ=r. Let fₕ be the mean of the colour at the next exit from h. With the stationary distribution π and the principal part Q_HH of the generator on H (exits included in the diagonal),

    M=−diag(π_H) Q_HH,    (Mf)ₕ=Σ_{e∋h} bₑ b(x).

The second equation comes from conditioning on the first jump. Stationarity and expansion of the squares give

    fᵀMf = Σₑ mₑ fₕ² + (1/2) Σ_{h,k∈H, h≠k} F_{hk}(fₕ−fₖ)².

Computing (1) with the flow at entry therefore gives

    −rρ² = Σₑ aₑ b(x) fₕ
          = fᵀMf + 2 Σₑ mₑ dₑ b(x) fₕ
          ≥ −Σₑ mₑ dₑ².

The dissipation of each edge is 4mₑ dₑ artanh dₑ. The function u↦√u artanh √u is increasing and convex on [0,1), as the series u+u²/3+u³/5+… shows. Jensen's inequality then gives

    σ_{X,H} ≥ 4rρ artanh ρ = 2ρ artanh ρ.                   (3)

Only edges between X and H are counted here. Neither dissipation inside H nor dissipation inside X is used to pay for (3).

## 3. A short proof that no finite machine attains equality

If the whole dissipation equals the right side of (3), all edges inside X are balanced. With πˣ the stationary distribution conditioned on X,

    K=Q_XX + diag(λ_b)

is self-adjoint. Impose the condition that the observed path does not visit H, and multiply by the weight exp(∫λ_b dt). By construction this returns exactly the original Pα. The operation uses observed information only. For the candidate it amounts to adding λ_b to the diagonal exponents between jumps, that is, to using the semigroup of K.

Hence ⟨1,exp(tK)1⟩_{πˣ}=1 for all t≥0. Differentiating twice gives ‖K1‖²=0. The off-diagonal entries are non-negative, so K is a finite equilibrium generator, and reading the colours of X realises Pα exactly. This contradicts the theorem of the first note. So no finite machine attains the limiting value. The next section shows how close a fixed number of states can come to it.

## 4. Comparing forward and backward paths by the dissipation inside X alone

Suppose the whole dissipation exceeds the right side of (3) by at most s. The dissipation σₓ of the edges inside X is then at most s. The boundary dissipates a positive amount, so bounding the relative entropy between the forward and backward paths of the whole machine does not give s. We use the following local estimate instead.

### Lemma

For any stationary finite chain and any set D of edges that contains both directions of each of its edges, put

    L_D = Σ_{i→j∈D} log(Fᵢⱼ/Fⱼᵢ)

over the jumps of this kind in the interval [0,t]. If σ_D is finite, then with an absolute constant C

    E min(1,L_D²) ≤ C t σ_D.                                 (4)

**Proof.** Let hᵢⱼ be the logarithm for the edge cut off to [−1,1], and 0 outside D. Then h is antisymmetric. The probability that at least one jump occurs at which the cut-off value differs from the original is at most C t σ_D, because a+b≤C(a−b)log(a/b) whenever |log(a/b)|≥1. Also, for all positive a,b,

    (a+b) min(1,log²(a/b)) ≤ C(a−b)log(a/b).

This follows from |a−b|/(a+b)=tanh(|log(a/b)|/2).

Let Y be the cut-off sum. Write the compensated jump sums for the stationary forward and the stationary backward direction on the same path:

    M₊=Y−∫ Σⱼ Q_{Xᵤj} h_{Xᵤj} du,
    M₋=−Y−∫ Σⱼ Q†_{Xᵤj} h_{Xᵤj} du.

Here Xᵤ is the state of the whole chain at time u, and the integrals run from 0 to t. Each is the final value of a martingale in the corresponding direction. Its mean square is t times the sum of the products of the flows in that direction and h², so both are at most C t σ_D. On the other hand

    2Y=M₊−M₋+∫ Σⱼ (Q_{Xᵤj}−Q†_{Xᵤj}) h_{Xᵤj} du.

The last integrand is non-negative at every point, and the expected value of the integral is at most 2tσ_D. Using min(1,x²)≤|x| and the mean squares above, and adding the probability that something was cut off, we obtain (4).

### Application to paths that do not touch H

Let P⁺,P⁻ be the forward and backward stationary path measures; in this paragraph only, P refers to hidden paths. On intervals that do not visit H, the logarithm of the density ratio equals L_D for the edges inside X. The density of the geometric mean relative to the arithmetic mean of the two directions is 1/cosh(L_D/2). By (4) and the symmetry under reversal, the integral of the difference of the two over paths that do not visit H is at most C t σₓ. The difference here is that between the arithmetic and the geometric mean, and we used 1−1/cosh(v/2)≤C min(1,v²).

Multiply by the factor 2 for conditioning the start on X and by exp(∫λ_b dt). The observed law of the arithmetic mean of the two directions is the original Pα. The operator for the geometric mean is self-adjoint with respect to πˣ:

    Gᵢⱼ=√(Qᵢⱼ Q†ᵢⱼ)   (i≠j, i,j∈X),
    Gᵢᵢ=Qᵢᵢ+λ_{b(i)}.

So the mass that G gives to any event of the colour path is at most that of Pα, and the difference is at most

    C t exp(Λt) s.                                           (5)

### Connection with the lower bound of the previous note

The method of the [previous note, from Section 2 on](dissipation-scale.md), applies unchanged under (5). These are the points affected by the change.

- The row sums of G are at most Λ, so the row sums of the operators and interval conditions for time t are at most exp(Λt). They are uniformly bounded for fixed times. The integration parameter a=100 is larger than Λ, so the integral against exp(−at) and its first moment are finite. The errors in (1) and (2) of that note therefore remain O(s) and O₂(√s).
- For the part L between equal colours, the largest eigenvalue is at most −1, because on the event that the colour does not change the value for G is at most that of the target. This does not use the size of the error in (5). The estimate for the inverse at parameter 0 also remains.
- The subsequent recovery of the classes, the three types and the rotation needs only these estimates, non-negativity and self-adjointness. Take πˣ as the mass on the candidate.

So the states inside X alone must number at least c Aα(√s), and the whole machine clearly needs at least as many. This gives a lower bound of the same order as (2), and also proves that the excess is positive for each fixed m.

## Prior work and scope of the proof

[Formulas A28 and A29 in the authors' version of Skinner and Dunkel](https://math.mit.edu/~dunkel/Papers/2020SkDu_EPR.pdf) give the cost of a symmetric three-letter round trip that uses two opposite flows. [Section 9 of Petkov](https://hexagonmath.org/pdf/2611.00657v1) treats the optimal cost for round-trip counts, including the asymmetric case, and attributes this symmetric special case to earlier work. The value of the boundary cost here agrees with theirs: set the probability that the two neighbours of H differ to (1+ρ²)/2 and match the frequencies. We therefore do not claim the value itself as new. Section 2 is a short derivation of the required bound from the boundary edges alone, in the setting of this note, where the colours on both sides may be split into hidden states in any way.

The technique of splitting into forward and backward martingales has [precedents for additive functionals of stationary processes](https://www.sciencedirect.com/science/article/pii/S0246020399800089). The estimate for the cut-off logarithmic flow in Section 4 is proved here directly. The two-letter sensor of [Dobrynin and Stroujkova](https://arxiv.org/abs/2611.24898) also gives a positive lower bound on dissipation from a time-symmetric record. What this note adds is to show, for one fixed path law, the value of the infimum, that no finite machine attains it, and the order of the excess in the number of states.

The target of this note has three letters. Whether a positive infimum can remain unattained with two letters, and whether that happens for the particular renewal process of Aznagulov, is not part of the conclusion.
