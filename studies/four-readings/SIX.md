# Six binary readings can rule out every countable equilibrium explanation

[Overview](README.md) · [Positive eigenfunction](JACOBI.md) · [Four readings](COUNTABLE.md)

## 1. The statement

**Theorem.** For all sufficiently small positive $`\delta`$ the following stationary reversible binary source has a law of six consecutive readings with these properties.

- All 64 probabilities are positive. The distribution is unchanged on exchanging the two colors and tends to six independent fair bits as $`\delta\downarrow0`$.
- In **every** equilibrium explanation of these probabilities, the hidden state determines a color and an angle with the same specified stationary measure and the same transition probabilities to the next color and angle, even given the full state.
- The angle has a strictly positive continuous density. No countable equilibrium chain supplies the data. All longer observed word probabilities are fixed.

In contrast [four binary readings always have a countable equilibrium realization](COUNTABLE.md), and [four with color symmetry even have a finite one](SYMMETRIC.md). As usual, the equilibrium question concerns symmetric stationary edges of a Markov chain on a standard Borel space, with a displayed bit on each state.

## 2. Constructing the source

Use $`\beta=2\pi\sqrt2/100`$ and the angles, functions and spectral edge in [the positive eigenfunction lemma](JACOBI.md). Put $`E=L(\delta)`$, $`h=h_\delta`$, and take $`\delta`$ small enough for that lemma and $`E<11/5`$. For $`a=+1,-1`$ let
```math
     e_a=(\cos(\beta/2), a\sin(\beta/2)),\qquad
     T_a\theta=a\beta-\theta,\qquad
     b_a(\theta)=\sqrt{1+\delta\cos(\theta-a\beta/2)}.
```
Write $`T_a`$ also for the linear orthogonal reflection with axis $`e_a`$ on the plane. The sign $`+`$ means change color and $`-`$ means stay. From angle $`\theta`$ choose sign $`a`$ with probability
```math
              p_a^\circ(\theta)=\frac{b_a(\theta) h(T_a\theta)}
                                           {E h(\theta)} .        \qquad\text{(1)}
```
Apply its rule to the bit and reflect the angle by $`T_a`$. The probabilities sum to one by evenness of $`h`$ and $`H_\delta h=E h`$. Both are uniformly positive and tend uniformly to $`1/2`$. Begin with a uniform bit independent of an angle with density proportional to $`h^2`$ against uniform measure. The stationary edge density for sign $`a`$ is proportional to $`h(\theta)b_a(\theta)h(T_a\theta)`$, unchanged by reflection. This proves detailed balance and the stated positivity, symmetry and limit.

For an input word take its first bit with probability $`1/2`$ and integrate the product of (1) along its five specified reflections, weighting the initial angle by normalized $`h^2`$. This defines the probabilities exactly. The iteration in the lemma is convergent, with no finite truncation of the angle in the definition.

## 3. Why two steps matter

At a hidden state $`x`$ of any equilibrium explanation let $`p_a(x)`$ be the probability of sign $`a`$ next, and $`q_a(x)`$ the probability of sign $`a`$ twice in succession. In the source the two successive reflections cancel, including the ratios of $`h`$. For $`z=(\cos\theta,\sin\theta)`$ we have
```math
                       E^2 q_a=1+\delta e_a\cdot z.             \qquad\text{(2)}
```
In a competitor use these same two equations to **define** $`Z(x)\in\mathbb R^2`$ from $`q_+,q_-`$. The axes are independent. No circle constraint is imposed at this point.

The distribution of five readings determines $`\mathbb E|Z|^2`$. Indeed $`Z`$ is an affine function of two conditional probabilities for the future two steps. The previous two steps read backwards provide a conditionally independent copy of their indicator tests given the middle state. The same reasoning at a central **edge**, now using two more readings on each side of the two middle ones, determines
```math
     \mathbb E|Z(X_1)-T_A Z(X_0)|^2
               =2\mathbb E|Z|^2
                  -2\mathbb E[Z(X_1)\cdot T_A Z(X_0)] ,
```
where $`A`$ is the central observed sign. The cross term uses the two estimated vectors, with the reflection chosen by $`A`$. Reversibility supplies the backward test. Thus the input forces
```math
           \mathbb E|Z|^2=1,\qquad Z(X_1)=T_A Z(X_0)\quad\text{a.s.} \qquad\text{(3)}
```

## 4. What could split at one sign?

Each $`q_a`$ is unchanged across an edge of kind $`a`$, by (2)–(3). In fact
```math
                   p_a(X_0)p_a(X_1)=q_a(X_0)
                    \quad\text{on almost every such edge}.       \qquad\text{(4)}
```
To prove this use the symmetric edge measure restricted to kind $`a`$. Its marginal has density $`p_a`$ relative to stationarity. Both ends have $`p_a>0`$ almost surely there. In particular $`q_a>0`$ almost everywhere on $`\{p_a>0\}`$, by conditioning on the starting state. Since $`q_a\le p_a`$, these two positive sets agree up to null sets.

Restrict the edge further to $`q_a\ge1/l`$ for each integer $`l\ge1`$ of positive restricted mass, and normalize. This restriction is the same at either end. Set $`U=p_a(X_0)/\sqrt{q_a(X_0)}`$ and $`V=p_a(X_1)/\sqrt{q_a(X_1)}`$. They are bounded above and away from zero on the restriction. By the definition of $`q_a`$ and its edge invariance, $`\mathbb E[V\mid X_0]=1/U`$. Jensen gives $`\mathbb E[1/V\mid X_0]\ge U`$. Symmetry gives equality of the two means since $`\mathbb E[1/V]=\mathbb E[1/U]=\mathbb E V=\mathbb E U`$. Strict convexity forces $`V=1/U`$. Taking the union over $`l`$ proves (4).

Use a conull set of states from which almost every transition stays in the set and satisfies all these relations. This is obtained by excluding null exceptional sets and then the states with positive probability of reaching them in any finite number of steps. At any state in this set a positive $`q_a`$ allows us to follow that sign to another such state.

## 5. No greater radius is possible

Suppose at a state in this set $`Z`$ has radius $`r>1`$ and angle $`\theta`$, taken modulo $`2\pi`$. Write $`t=\delta r`$. The radius cannot change in (3). At every state reached at that radius,
```math
                      E^2 q_a=1+t\cos(\theta-a\beta/2) .          \qquad\text{(5)}
```
Along an alternating sequence of signs one can unfold the angles to ordinary steps of length $`\beta`$. Start at index zero with angle $`\theta`$. At index $`j`$ the physical angle is $`(-1)^j(\theta+j\beta)`$, and the sign on the edge to $`j+1`$ is $`a=(-1)^{j+1}`$. The same sign traverses this edge backwards. Substitution in (5) gives the edge weight
```math
               d_j=\sqrt{1+t\cos(\theta+(j+1/2)\beta)} .
```
Use this formula only where the steps are possible. The unfolding follows by the formula for $`T_a`$. At each index the two incident edges have opposite signs.

For every such finite segment, for arbitrary real numbers $`u_j`$ on it,
```math
                        2\sum_j d_j u_j u_{j+1}
                                    \le E \sum_j u_j^2 .         \qquad\text{(6)}
```
Indeed by (4), $`d_j=E\sqrt{p_a(x_j)p_a(x_{j+1})}`$ on that edge. Bound the doubled product by the two corresponding squares. At each internal index the two probability coefficients sum to one, and at an end we use at most one. This proof works even if some states repeat in the segment.

### A full orbit

For $`\delta<t<1`$ both signs are everywhere possible. Take longer and longer segments, and use $`u_j=f(\theta+j\beta)`$ for a continuous real function on the circle. Divide (6) by the length. The rotation averages converge to circle integrals, by the geometric sum on Fourier modes and uniform trigonometric approximation. This gives $`\langle f H_t f\rangle\le E\langle f^2\rangle`$. Continuous functions are dense and $`H_t`$ is bounded. Thus $`L(t)\le E`$, contrary to [the lemma](JACOBI.md).

### An orbit that might terminate

For $`t\ge1`$ use the representative angle in $`[-\pi,\pi]`$. If $`|\theta|>\beta/2`$, take the sign of $`\theta`$. Its value of $`q_a`$ is at least the other one since $`\sin|\theta|\ge0`$. At least one is positive since $`p_++p_-=1`$ and positive sets agree. After this move the absolute angle is $`||\theta|-\beta|`$. Thus in finitely many moves we reach $`|\theta|\le\beta/2`$.

There we can unfold at least the seven indices $`-3,\ldots,3`$. Indeed for each intervening edge $`|\theta+(j+1/2)\beta|\le3\beta<0.3`$, so $`d_j\ge\sqrt{1.9}`$ and the required sign has positive probability. Now (6) with all values one gives
```math
                             E\ge 12\sqrt{1.9}/7>11/5,
```
again impossible. This argument covers zero probabilities farther out without assuming an infinite continuation.

We have proved $`r\le1`$ almost surely. Equation (3) forces $`r=1`$.

## 6. Unique transition probabilities and measure

At unit radius write the argument of $`Z`$ as $`\theta`$. The reference probabilities in (1) have across-edge products equal to (2). By (4) the actual forward probability divided by the reference one is the reciprocal of the corresponding ratio on the reversed edge. The average logarithm is therefore zero by symmetry. It is integrable since the reference probabilities are uniformly positive and the actual probabilities on this circle are bounded below by $`q_a\ge(1-\delta)/E^2`$. Conditioning instead on the initial state, that average equals
```math
                    \mathbb E\sum_a p_a(X_0)
                            \log\frac{p_a(X_0)}{p_a^\circ(\theta)} .
```
Nonnegativity and strictness of relative entropy prove equality with (1) given the full hidden state.

Finally let $`\mu`$ be the joint law of the bit and angle. Dividing $`\mu`$ by $`h^2`$ gives a measure invariant under both sign actions, by detailed balance and strict positivity of $`b_a h(\theta) h(T_a\theta)`$. The product of the two reflections changes the color once and rotates by $`2\beta`$ up to sign. Its square fixes the color and gives an irrational rotation. Thus on each color the divided measure is proportional to uniform measure. The change action gives equal masses on the two colors. Normalization recovers exactly the stationary measure specified in Section 2. This proves the theorem. $`\square`$

## 7. What the result uses

The positive eigenfunction normalization is a ground-state transform. The analytic lemma and references for that ingredient are [given separately](JACOBI.md). The two-sided estimate of predictions comes from the same conditional independence as in [the three-color construction](THREE-COLORS.md). The new part proposed here is to encode planar coordinates in **two-step returns of the same kind** and force the entire motion from two more central readings. The spectral comparison and the finite-segment argument are both needed to rule out competitors.

Six is an upper bound on the minimum window length in the binary problem. The separate [five-bit theorem](FIVE.md) lowers the bound to five and proves minimality. The assertion for $`\delta`$ is for all sufficiently small positive values, without an optimized threshold. No measurement error or infinite-word input is required in the theorem.
