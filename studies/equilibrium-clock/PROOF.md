# The sharp cost of measuring time from two equilibrium states

[Overview](README.md) · [Information inequality](../occupation-clock/PRECISION.md#2-an-information-bound-for-a-time-measurement)

## 1. Two extreme budgets give the same constant

Fix $`0<a<B<\infty`$. Start a time-homogeneous Markov process $`X`$ in stationarity. Require a strongly continuous self-adjoint transition semigroup on $`L^2`$ of its stationary probability. Spaces and readings are standard Borel. The design can depend on the budget and on the interval, but **nothing** given to the instrument or the estimator depends on the unknown lag $`t\in[a,B]`$ except through the two states.

Use the worst-case mean squared error

```math
 R=\sup_{a\le t\le B}\mathbb E_t(\widehat t-t)^2
```

with no constraint on bias. All information is in nats. Consider the infimum over designs and estimators in each of the following experiments, for a budget $`K`$.

- **Information budget.** At the start keep a reading $`S`$ with $`I(S;X_0)\le K`$. The reading is conditionally independent of the future given $`X_0`$. At the end use the entire state $`X_t`$. Any initial side information available to the estimator goes into $`S`$.
- **State budget.** Use a finite continuous-time chain on at most $`\lfloor e^K\rfloor`$ states, with a uniform stationary law and symmetric jump rates. Read the state at the two ends.

Write the two infima as $`R_{\rm info}(K)`$ and $`R_{\rm states}(K)`$, respectively. Then

```math
 \boxed{\lim_{K\to\infty}K R_{\rm info}(K)
       =\lim_{K\to\infty}K R_{\rm states}(K)=2B^2.}            \qquad\text{(1)}
```

In particular, for $`b`$ bits, substitute $`K=b\log 2`$. The first experiment allows a continuum of outcomes even at the start. The second limits the **whole system**. The same answer holds for intermediate restrictions, including at most $`2^b`$ possible messages at each endpoint, with the same encoder at both.

There is also a necessary condition on **every** sequence of designs in the first experiment with $`KR\to 2B^2`$. Write $`H(s)=I(S;X_s)`$. Then

```math
 \frac{H(s)}K\longrightarrow (1-s/B)_+
 \quad\text{uniformly on }[0,\infty).                        \qquad\text{(2)}
```

In fact the measures of information loss divided by $`K`$ converge in total variation to uniform probability on $`[0,B]`$. This constrains the process even at times earlier than $`a`$. These are leading-order statements. They say nothing about the disappearance of the last few nats.

No limit on transition rates is imposed in (1). The upper bound is an existence argument. Its graph and the decoder need not be small or efficient.

## 2. A lower bound that sees the entire history of information loss

For $`0<s\le u<v`$ and a partition $`\mathcal P`$ of $`[0,s]`$ write

```math
 D_s(\mathcal P)=\sum_{[x,y]\in\mathcal P}
       \frac{(y-x)^2}{H(x)-H(y)} .
```

A zero denominator makes the sum infinite. Information is nonincreasing by data processing. If $`g`$ is any bounded real statistic of $`(S,X_t)`$ with mean $`m(t)`$ then

```math
 |m(v)-m(u)|^2
 \le \frac{v-u}{2D_s(\mathcal P)}
             \int_u^v \mathrm{Var}_t(g)\,dt .          \qquad\text{(3)}
```

For finite $`S`$ the joint density relative to the product of the marginals at time zero is bounded, and it evolves by the reversible semigroup freezing $`S`$. Apply the [partition inequality (1)](../occupation-clock/PRECISION.md#2-an-information-bound-for-a-time-measurement) there at each $`t\in[u,v]`$, extending the partition to $`t`$. It gives $`2D_s|m'(t)|^2\le\mathrm{Var}_t(g)`$. Integration proves (3).

For an arbitrary reading take increasing finite quantizations $`S_n`$ generating its sigma field. At each fixed time $`I(S_n;X_t)\uparrow H(t)`$. Indeed the joint densities are conditional expectations of the full density under the product probability. Use martingale convergence, Jensen and Fatou for $`x\log x`$ bounded below. The full density exists by finite mutual information. Approximate $`g`$ by bounded functions of $`S_n,X_t`$ in $`L^2`$ of the mixture of the two endpoint laws at $`u,v`$ and the average law on the intervening interval. Conditional expectations under this mixture suffice. This gives (3) by limits, including the zero-denominator case. The integrated laws can equivalently be defined by integrating on measurable rectangles, using strong continuity. Finally $`H`$ is continuous at every finite time. The product semigroup is strongly continuous on $`L^1`$ by density and contraction. The densities converge there as time varies, and their entropy integrands are uniformly integrable by Jensen applied to the integrable initial $`p_0\log p_0`$ with the product Markov operators. For example truncate that initial integrand into a bounded part and a part small in $`L^1`$, uniformly after every wait.

Clip the estimate to $`[a,B]`$, and average out any extra randomness. This can only lower risk. Its absolute bias is at most $`\sqrt R`$ and its variance at most $`R`$. For $`a\le s<B`$, (3) gives

```math
 1-\frac{2\sqrt R}{B-s}\le
        \sqrt{\frac{R}{2D_s(\mathcal P)}}\le
        \sqrt{\frac{KR}{2s^2}} .                            \qquad\text{(4)}
```

The last step uses Cauchy–Schwarz on the partition. For any sequence with bounded $`KR`$ let $`K`$ tend to infinity and then $`s`$ increase to $`B`$. This proves $`\liminf KR\ge 2B^2`$. The bound holds for biased estimates without any local regularity assumption on the estimates.

### Rigidity at equality

Suppose $`KR\to 2B^2`$. Put $`s=B-K^{-1/4}`$ in (4). Uniformly over all finite partitions of $`[0,s]`$,

```math
 K D_s(\mathcal P)\le B^2+o(1).
```

On the partition let $`p_i`$ be interval lengths divided by $`s`$ and $`q_i`$ the corresponding losses of information divided by $`K`$. Then $`\sum p_i=1`$, $`\sum q_i\le1`$ and

```math
 1\le\sum_i p_i^2/q_i=K D_s/s^2\le 1+o(1).
```

Thus $`\sum q_i\to1`$ and $`\sum_i (p_i-q_i)^2/q_i=o(1)`$, uniformly. Cauchy–Schwarz gives $`\sum_i |p_i-q_i|=o(1)`$. The supremum over interval partitions gives the variation norm of the difference of the two measures on $`[0,s]`$, by approximation of sets by finite unions of intervals. The remaining normalized loss after $`s`$ is $`o(1)`$ and $`H(0)/K\to1`$. Replacing the uniform law on $`[0,s]`$ by the one on $`[0,B]`$ costs $`o(1)`$ in variation. This proves (2) and the stronger assertion.

## 3. Distance in a negatively curved plane

For the construction use the upper half-plane $`\{(x,y):y>0\}`$ with metric $`(dx^2+dy^2)/y^2`$ and area $`dx\,dy/y^2`$. In polar coordinates area is $`\sinh r\,dr\,d\theta`$. Use the ideal triangle $`T`$ with vertices $`0,1,\infty`$, bounded by the two vertical lines and the semicircle joining 0 to 1. Let $`o`$ be its incenter. We record the elementary geometry used below.

- The area of $`T`$ is $`\pi`$, by integrating first over $`y\ge\sqrt{x(1-x)}`$. A point uniform in area in $`T`$ has $`\Pr(d(o,X)>R)\le C e^{-R}`$. Near the top vertex $`y\ge 2`$ one has $`d(o,X)\le \log y+C`$, by a horizontal move at fixed height and a vertical move. The area above height $`h`$ is $`1/h`$. The isometries permuting the three vertices give the other two ends, leaving a compact remainder.
- Reflect in the three sides with generators $`s_1,s_2,s_3`$. Words are multiplied by appending on the right, so $`ws_i T`$ is the reflection of $`wT`$ across its corresponding side. Delete consecutive equal letters to reduce a word. Distinct reduced words have disjoint triangle interiors. Indeed the three exterior half-planes are disjoint. A nonempty reduced word sends the interior of $`T`$ into the exterior half-plane of its first letter, by induction from the right. Apply this to the reduced difference of two words. Since the triangles contain disjoint disks of fixed positive radius, there are at most $`C e^R`$ words with $`d(o,wo)\le R`$ by the disk area formula.
- These triangles cover the plane up to a null set. For a point off all the countably many reflected sides choose a nearest center, which exists by the preceding finite count. If the point is outside its triangle, reflecting that center across a separating side strictly decreases the distance, a contradiction. Also every prefix center on a reduced word leading to $`wo`$ is at distance at most $`d(o,wo)`$ from $`o`$. Indeed the appended side separates the new center from $`o`$, by applying the inverse prefix and the same half-plane argument. Distances strictly increase. In particular the number of letters is bounded by $`C e^{d(o,wo)}`$. We only use this crude bound for a **single small move** between two well located points.

### An additive measurement in the plane

Let $`\epsilon\downarrow0`$. A jump goes to a point uniform in the hyperbolic disk of radius $`\epsilon`$ around the current point. Define $`Z`$ for one jump as the log of the old height divided by the new height. Given the radial length $`r`$ of that jump, at uniform angle $`\theta`$ it has the law

```math
 Z=\log(\cosh r+\sinh r\cos\theta).
```

For example take the center to $`\mathrm i`$ by translation and scaling, and map the unit disk to the half-plane by $`z\mapsto \mathrm i(1+z)/(1-z)`$. Use $`|z|=\tanh(r/2)`$ and reverse the angle if necessary. Hence the increments $`Z`$ are independent and identically distributed regardless of the initial point. This is the log-height method of [Golubev and Kamber, Lemma 4.1](https://arxiv.org/pdf/1712.10149#page=9), here mixed over step sizes.

Write $`\mu=\mathbb EZ`$ and $`\nu=\mathbb E Z^2`$. Uniformly in the angle,

```math
 Z=r\cos\theta+\tfrac12 r^2\sin^2\theta+O(r^3),\qquad |Z|\le r .
```

The density of $`r`$ is $`\sinh r/(\cosh\epsilon-1)`$ for $`0<r<\epsilon`$, so $`\mathbb E r^2\sim\epsilon^2/2`$. Consequently

```math
 \mu\sim\epsilon^2/8,\qquad \nu\sim\epsilon^2/4,\qquad
 \nu/\mu\longrightarrow2.                                  \qquad\text{(5)}
```

Run this walk at Poisson rate $`\lambda=v/\mu`$ for a chosen speed $`v`$. Write $`Z(t)`$ for the sum of the increments and $`L(t)`$ for the hyperbolic distance between the actual endpoints in the plane. Then

```math
 \mathbb E Z(t)=vt,\qquad \mathrm{Var} Z(t)=vt\,\nu/\mu.
```

For $`t\le B`$ and $`0<h\le v`$ one has

```math
 \Pr\{Z(t)>vt+h\}\le \exp(-c_B h^2/v).
```

For $`0<\alpha\le1`$ the log moment generating function of the centered sum is $`\lambda t(\mathbb E e^{\alpha Z}-1-\alpha\mu)\le C_B v\alpha^2`$, by (5) and bounded jumps. Optimize at a sufficiently small multiple of $`h/v`$.

Conditional on the total radial displacement $`L(t)`$ the endpoint direction is uniform, by rotation symmetry about the starting point. Thus the same height formula gives

```math
 0\le L(t)-Z(t)\le -\log\big((1+\cos\theta)/2\big) .
```

The upper bound has tail at most $`C e^{-x/2}`$ at level $`x\ge0`$. A zero displacement has zero discrepancy. In particular distance differs from the additive statistic by a uniformly bounded amount in $`L^2`$. This is why a comparison of two points can recover the elapsed time almost as precisely as if a direction had been supplied.

## 4. Folding onto finitely many triangle labels

Use $`N`$ labels, with $`N`$ even. For each generator choose an independent uniform perfect matching of the labels. Write $`i w`$ for applying the matchings in the order of the word starting from $`i`$. Each matching is an involution so reductions do not matter. Initially choose a uniform label $`i`$ and a uniform point of $`T`$ independently. A walk in the plane starting there projects a point $`wz`$, $`z\in T`$, to $`(i w,z)`$. The next disk jump, viewed in the current triangle coordinates, has exactly the original disk law. This gives a Markov walk on the labels and local points for any fixed matchings.

The projected walk is reversible with respect to uniform label times normalized area on $`T`$. For a jump from local position $`x`$ with label $`i`$ to position $`y`$ with label $`j`$, sum the disk density contributions from the words $`w`$ with $`iw=j`$. They use distances $`d(x,wy)=d(w^{-1}x,y)`$, and inversion bijects the reverse terms. All sums are nonnegative and the triangle tiling gives row integrals one. In particular at each jump number the local position is uniform in area, even though successive positions are dependent.

Put $`D=\log N`$ and for now choose

```math
 \epsilon=D^{-1},\qquad v=(D-4D^{2/3})/B,\qquad
 \lambda=v/\mu=O_B(D^3).
```

Only large $`D`$ matter. The decoder uses the two **labels alone**. Among reduced words $`w`$ with at most $`M=\lceil D^{40}\rceil`$ letters that send the initial label to the final label and satisfy $`d(o,wo)\le D-D^{2/3}`$, return $`d(o,wo)/v`$ clipped to $`[a,B]`$ if the word is unique. Otherwise return $`a`$.

### Why a fixed choice of matchings works at every lag

For a fixed nonempty reduced word of length $`m\le 2M`$, the probability of returning to a given initial label is at most $`C m^2/N`$. Expose the matched partners successively. Until a vertex is revisited, the next needed edge at the current vertex is fresh because its color differs from the one just used. There are at least $`N-2m-1`$ choices for its partner, and at most $`m`$ previously visited labels. A union bound proves the claim. Thus for any two different reduced words of length at most $`M`$ the chance of equal final labels from the same start is at most $`CM^2/N`$, by using their reduced difference.

The entire plane path and the initial label can be sampled before drawing the matchings. Check the first $`\lceil D^4\rceil`$ jump numbers, including zero. For each of their actual words of length at most $`M`$, the number of possible competing words within the allowed radius is at most $`C e^{D-D^{2/3}}`$ by packing. The chance of any collision, averaged over matchings and paths, is at most

```math
 C (1+D^4) M^2 e^{-D^{2/3}} .                              \qquad\text{(6)}
```

Fix matchings with probability of this path event at most (6). This is one choice for the whole interval, without choosing a new graph according to time.

The chance of more than $`\lceil D^4\rceil`$ jumps by $`B`$ is smaller than every negative power of $`D`$ by the Poisson tail. At all of the indicated jump numbers require the local points to be within $`12\log D`$ of $`o`$. The failure probability is $`O(D^{-8})`$ by the triangle tail and a union bound. Between two consecutive such points the two corresponding centers in the plane are at distance at most $`24\log D+\epsilon`$. Thus the change in reduced word requires at most $`C D^{24}`$ letters by the prefix bound applied in the previous triangle frame. Summing over the jump numbers shows the actual word always has length at most $`M`$ on this event for large $`D`$.

At any fixed $`t\le B`$, uniformly in that choice, the upper tails in section 3 give

```math
 \Pr\{L(t)>vt+2D^{2/3}\}
 \le e^{-c_B D^{1/3}}+C e^{-D^{2/3}/2}.
```

Except on the preceding exceptional events, the center distance differs from $`L(t)`$ by at most $`24\log D`$ and is at most $`D-D^{2/3}`$. The decoder then finds the true word. The total failure probability is $`o(1/D)`$ uniformly for each lag, as required for worst-case risk. A simultaneous bound on radial fluctuations at all lags is unnecessary.

On success, clipping cannot increase the error and before clipping the estimation error is

```math
 (Z(t)-vt)/v + (L(t)-Z(t))/v + O(\log D/v).
```

The second and third summands have $`L^2`$ norm $`o(D^{-1/2})`$ together. On failure the squared loss is at most $`(B-a)^2`$. Hence the worst-case risk of this projected walk with its decoder satisfies

```math
 R\le (2+o(1))B/v+o(1/D)=(2B^2+o(1))/D .                  \qquad\text{(7)}
```

## 5. A finite uniform chain within the budget

A growing continuum of hidden variables was used only to design the walk. We now remove it. For large real $`K`$ take

```math
 m=\lceil K^{50}\rceil,\qquad
 N=2\left\lfloor e^K/(2m)\right\rfloor,\qquad D=\log N\sim K.
```

The matching argument uses this $`N`$. Split the local triangle into $`m`$ pieces of equal area. We can arrange for a fraction $`1-O(D^{-12})`$ of the pieces to have diameter at most $`\eta=D^{-10}`$. Indeed cover the ball about $`o`$ of radius $`12\log D`$ by at most $`C D^{32}`$ sets of diameter at most $`\eta`$ by packing disjoint disks of radius $`\eta/4`$ and using a maximal separated net. Partition the part of the triangle inside this ball accordingly. In each set cut as many cells as possible of area $`\pi/m`$, possible by nonatomicity. The total remaining area, including the triangle tail, is $`O(D^{-12}+D^{32}/m)=O(D^{-12})`$. Divide the remainder into cells of the same area without a diameter requirement.

On the $`Nm`$ cells take the one-jump probabilities $`A`$ obtained by sampling a uniform point in the source cell, making a projected disk jump, and recording the resulting cell. Detailed balance and equal areas give $`A=A^*`$, with row sums one. Use the genuine continuous-time generator

```math
 G=\lambda(A-I).
```

It is symmetric and has uniform stationary distribution. The decoder ignores the local cell index.

Here is an error bound for resampling within the cells. For two centers in the same good cell, the laws of the next disk jump in the plane differ in total variation by at most $`C\eta/\epsilon`$. Their symmetric difference is contained in the annulus of radii $`\epsilon\pm\eta`$ around either one, and their common disk area is of order $`\epsilon^2`$. Projection cannot increase the distance. Start the chain and the projected walk in the same cell and use common Poisson opportunities. While their cells match, couple the next cells with disagreement probability at most $`C\eta/\epsilon`$ on a good cell, allowing arbitrary error on a bad cell. The point of the projected walk at each jump number has uniform local area marginal. The probability of any discrepancy through the first $`\lceil D^4\rceil`$ opportunities is therefore

```math
 O(D^4(\eta/\epsilon+D^{-12}))=o(1/D).
```

This estimate uses unconditional probabilities of visits to bad cells, avoiding any assumption of uniformity after conditioning on earlier successful couplings. The Poisson tail bound still applies. The bounded loss and (7) give $`\limsup K R_{\rm states}(K)\le2B^2`$. The state experiment is available in the information experiment. Together with section 2 this proves (1). $`\square`$

If irreducibility is wanted, add uniform independent replacement at rate $`D^{-3}`$. The chance it affects any reading through $`B`$ is $`O_B(D^{-3})`$, negligible on this scale.

## 6. What is known and what the comparison adds

- The temporal Fisher information bound by entropy production for jump processes has a direct predecessor in [Nishiyama and Hasegawa, equations (27) and (36)](https://arxiv.org/pdf/2504.04790#page=5). The earlier [partition proof](../occupation-clock/PRECISION.md#2-an-information-bound-for-a-time-measurement) uses reversibility for general semigroups. Section 2 integrates it over **different** times, which handles bias, arbitrary finite mutual information and equality constraints on the loss measure.
- [Optimal time estimation and the clock uncertainty relation](https://arxiv.org/abs/2406.19450) studies jump sequences observed through the interval. Our estimator sees only the two endpoint readings, and the whole system may start and remain at equilibrium.
- [Golubev and Kamber, Section 4](https://arxiv.org/pdf/1712.10149#page=9) analyze hyperbolic distance using independent log-height increments. The distance method here uses this established fact. [Budzinski, Curien and Petri](https://arxiv.org/abs/1910.11809) study the diameter of compactified random surfaces obtained from ideal triangles. Our three matchings give a different model. We require recovery of one typical displacement up to a radius close to log volume. We neither require a globally large injectivity radius nor prove a mixing cutoff.
- The combination in (1) uses the small-step ratio in (5), the collision estimate for one path, and an equal-area compression whose logarithmic cost is negligible. It identifies an exact asymptotic cost over all reversible processes and a necessary loss profile.

The theorem does not optimize finite-bit constants, the number of jumps or the work to construct and decode the graph. Equation (2) concerns mutual information relative to the starting budget. In particular it does not imply closeness in total variation of the underlying state law to an independent pair after $`B`$.
