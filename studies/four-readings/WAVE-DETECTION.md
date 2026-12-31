# Observing the accumulated turn through binary signs

[Extrapolation theorem](WAVE-HORIZON.md) · [Smooth comparison family](WAVE-TANGENT.md)

We prove [both assertions (2)](WAVE-HORIZON.md#2-witnesses-and-allocation-of-the-budgets) about the family with step $`\omega+t`$. Use $`N=n-1`$ transitions for $`n`$ bits. Constants can depend on the fixed small positive amplitude. The test never needs to see a hidden angle.

## 1. A walk observed on the integers

Given the signs $`A_j`$ of the displayed transitions, set
```math
           L_0=0,\qquad L_{j+1}=L_j+(-1)^j A_j,\qquad
                       \phi_j=\theta+(\omega+t)L_j ,
```
where $`\theta`$ is the initial hidden angle. Only the $`L_j`$ are observed. The actual angle is $`(-1)^j\phi_j`$. Since $`x_t`$ is odd, the probability to increment $`L`$ by $`d=\pm1`$ given the past and $`\theta`$ is $`(1+d x_t(\phi_j))/2`$. Write $`Q_t`$ for the corresponding walk on phase with moves by $`\pm(\omega+t)`$.

The integer walk has reversible measure $`\pi_t(\theta+(\omega+t)l)`$ at $`l\in\mathbb Z`$ and edge conductance
```math
                      C_t(\phi)=\pi_t(\phi)(1+x_t(\phi))/2
```
at the edge starting to the right from phase $`\phi`$. This follows from reflection balance and evenness of the density. The masses and conductances are bounded above and away from zero uniformly for small $`|t|`$. The measure on integers need not be finite.

### Displacements

For any $`k,l\ge0`$ with $`l\ge1`$ and any initial state, conditionally even at time $`k`$,
```math
 \begin{split}
    c l\le\mathbb E |L_{k+l}-L_k|^2\le C l,\qquad
          \mathbb E |L_{k+l}-L_k|^{2j}\le C_j l^j\quad(j=2,3,4).
 \end{split}                                                     \qquad\text{(1)}
```
Use the coordinate whose difference across each edge to the right is the reciprocal of its conductance. Its value at the walker is a martingale with increments uniformly bounded above and away from zero in absolute value. The second moment follows by orthogonality, and the higher bounds by expanding even powers of the partial sums successively. The term with one increment has mean zero, the others cost at most a constant times one plus the previous moment of order $`2j-2`$. Coordinate distance and ordinary distance are comparable.

We also use the uniform point-probability bound
```math
             \sup_{i,j} P^l(i,j)\le C(1+l)^{-1/2}                \qquad\text{(2)}
```
for any such integer walk $`P`$. Here is a proof also giving the finite version needed for [memory](WAVE-MEMORY.md). Start at one point and let $`f_l`$ be the time-$`l`$ density against the reversible masses, $`B_l=\|f_l\|_2^2`$. Then
```math
            B_l-B_{l+1}=\langle f_l,(I-P^2) f_l\rangle
                         \ge c\sum_i(f_l(i+2)-f_l(i))^2 .
```
On each parity telescope $`f_l^2`$ from an end where it vanishes. Cauchy–Schwarz gives $`\|f_l\|_\infty^2\le C\sqrt{B_l(B_l-B_{l+1})}`$. Since $`B_l\le\|f_l\|_\infty`$, this gives $`B_l-B_{l+1}\ge c B_l^3`$, so $`1/B_l^2`$ increases by at least a positive constant per step. Split the time into two halves and use reversibility and Cauchy–Schwarz on the densities from the two specified endpoints. This proves (2).

For a finite path on $`q`$ vertices with positive loops at both ends and similarly comparable unnormalized masses and edge weights, $`P^2`$ also connects the two parities by edges near the ends. Telescope from a vertex with $`f_l\le C/q`$ along this connected graph. The displayed supremum bound then has an added $`C/q^2`$, so the cubic decrement holds until $`B_l\le C'/q`$. This gives
```math
             \sup_{i,j} P^l(i,j)\le C((1+l)^{-1/2}+1/q).        \qquad\text{(3)}
```
Moreover summing squared differences along paths of length $`O(q)`$ gives $`\mathrm{Var}_{\rm stat}(f)\le C q^2\langle f,(I-P^2)f\rangle_{\rm stat}`$ by Cauchy–Schwarz. Thus the absolute gap is at least $`c/q^2`$. At $`l=q^2`$ the centered densities relative to normalized stationarity have bounded $`L^2`$ norm by (3). Contract them by a sufficiently small constant in $`O(q^2)`$ more steps. Splitting the elapsed time into two equal parts shows that, at and after $`C_1 q^2`$ steps, every transition is at least half the stationary mass of its destination.

## 2. Two bounded corrections at the base frequency

Write
```math
                  \gamma=\int \exp(\mathrm i\phi)\pi(\phi)\,d\phi/(2\pi).
```
Here the density is against uniform angle measure. By [the first density harmonic](WAVE-TANGENT.md#2-the-first-harmonics), $`\gamma=-a\cot(\omega/2)/2+O(a^2)\ne0`$. There are smooth bounded functions $`u,v`$ on the circle satisfying
```math
        (I-Q_0)u=\exp(\mathrm i\phi)-\gamma,\qquad
                           (I-Q_0)v=x_0 .                         \qquad\text{(4)}
```
Indeed the right sides have zero mean against $`\pi`$, the second by oddness. For either right side $`g`$, multiply the equation by $`\pi`$ to obtain
```math
       B_--B=\pi g,\qquad B=C_0(u_+-u),
```
using $`C_0`$ here for the base conductance and $`u`$ for the unknown. Solve the first difference by Fourier division, adjusting the constant in $`B`$ so that $`B/C_0`$ has uniform mean zero. Solve the second difference by the same method. The irrational estimate in [the wave proof](WAVES-NEWTON.md#5-analytic-control-through-one-step) and smoothness permit any fixed number of derivatives.

For any length-$`m`$ interval $`I=[k,k+m)`$ of integer times set
```math
       B_I(t)=m^{-1}\sum_{j\in I}\exp(\mathrm i\phi_j),
     \qquad Z_I(t)=m^{-1}\sum_{j\in I}\exp(\mathrm i(\omega+t)L_j).
```
They differ by the common unit factor $`\exp(\mathrm i\theta)`$. For $`p=2,4,8`$ and all small $`t`$,
```math
                        \|B_I(t)-\gamma\|_{L^p(\Pr_t)}
                                          \le C(m^{-1/2}+|t|).   \qquad\text{(5)}
```
In fact by (4) the difference equals
```math
 \frac{u(\phi_k)-u(\phi_{k+m})}{m}
        +\frac1m\sum_{j\in I} (Q_t-Q_0)u(\phi_j)
        +\frac{\text{sum of bounded martingale differences}}m . \qquad\text{(6)}
```
The middle summands are $`O(|t|)`$ uniformly by smoothness of the family. The martingale bound is as in (1). In particular $`Z_I(0)/\gamma`$ estimates the inverse initial phase at root mean square cost $`O(m^{-1/2})`$ under the reference. No choice of a likely initial angle was made.

Similarly $`L_{k+l}-L_k`$ is the sum of a bounded difference $`v(\phi_k)-v(\phi_{k+l})`$, a martingale sum, and
```math
                \sum_{j=k}^{k+l-1}\big(x_t-x_0+(Q_t-Q_0)v\big)(\phi_j).
                                                                    \qquad\text{(7)}
```
The summands in (7) vanish identically at $`t=0`$ and have bounded first derivative there. These decompositions will be used also inside derivatives of expectations.

## 3. First variation of whole-word probabilities

Work with the joint density of the initial angle and the observed word, against uniform measure and counting measure. For a fixed word and angle, $`L_j`$ is fixed as $`t`$ changes. The score $`S_t`$ is the first derivative of the log density. It consists of a bounded initial term and martingale differences of size at most $`C(1+|L_j|)`$, by differentiating the sign probabilities at $`\theta+(\omega+t)L_j`$. The second log derivative is bounded by $`C(1+\sum_{j<N}(1+|L_j|^2))`$. Hence, uniformly for small $`t`$,
```math
             \|S_t\|_2\le C N,\qquad
               \mathbb E_t|\partial_t S_t|\le C N^2 .            \qquad\text{(8)}
```
Use (1) and martingale orthogonality. Integrating the second derivative of the density, given by the density times $`S_t^2+\partial_t S_t`$, bounds the absolute-sum Taylor remainder of the observed probabilities by $`C N^2 t^2`$.

We need a lower bound of order $`N`$ on the **observed** first derivative. Let $`m=\lfloor\kappa N\rfloor`$ with small fixed $`\kappa>0`$ to be chosen, let $`I=[0,m)`$, $`J=[N-m,N)`$, and put
```math
           D=L_{N-m}-L_m,\qquad
        F_t=D\,\mathrm{Im}\{\overline{Z_I(t)}Z_J(t)\}
            =D\,\mathrm{Im}\{\overline{B_I(t)}B_J(t)\}.
```
In particular $`F_0`$ is a test of the observed word alone. All estimates in this section are for sufficiently large $`N`$, with $`m\ge1`$. Derivatives of expectations below are evaluated at zero.

### Moving the test along with the law

We claim
```math
                        \left|\frac{d}{dt}\mathbb E_t F_t
                                         \big|_{t=0}\right|
                                              \le C_\kappa\sqrt N .        \qquad\text{(9)}
```
Here is a detailed check to control the effect of estimating the initial phase.

In the product $`\overline{B_I}B_J`$ write $`B_J=\gamma+(B_J-\gamma)`$. With the latter difference apply (6). The martingale term disappears in expectation for every $`t`$, since $`D`$ and $`B_I`$ are known by time $`N-m`$ in the filtration including $`\theta`$. In differentiating the middle term at zero its summands vanish, leaving only their uniformly bounded derivatives at fixed phase. Its contribution is $`O(\sqrt N)`$ by (1). For the boundary term divided by $`m`$, differentiation of the measure costs $`C N^{3/2}/m`$ by (8) and $`\|D\|_2\le C\sqrt N`$. Differentiation of the integrand costs $`C N/m`$ since each derivative of a phase factor at fixed word inserts $`L_j`$ of $`L^2`$ norm $`O(\sqrt N)`$. These estimates apply to the early average as well as the two boundary values.

For the product $`\overline{B_I}\gamma`$ subtract $`\overline\gamma`$ from the early average, which does not change its imaginary part after multiplication. Now use the decomposition (7) of $`D`$. Its martingale part disappears, since the early average is known by time $`m`$. The derivative coming from the sum in (7) costs at most $`C N/\sqrt m`$ by (5). The bounded boundary term times the early error has $`L^2`$ norm $`O(1/\sqrt m)`$ at zero, so the derivative of the measure costs $`C N/\sqrt m`$ by (8). The derivatives of the integrand cost $`C\sqrt N`$ by (1). This proves (9).

### Holding the observed test fixed

In contrast, differentiating $`F_t`$ at a fixed word gives
```math
 \partial_t F_t|_0
      =D\,\mathrm{Re}\left\{
        \overline{B_I(0)}\frac1m\sum_{j\in J}L_j e^{\mathrm i\phi_j}
      -\overline{\frac1m\sum_{j\in I}L_j e^{\mathrm i\phi_j}}\, B_J(0)
                                      \right\},
```
with phases at $`t=0`$. Replace $`L_j`$ in the first sum by $`D`$ and in the second by zero. In expectation this costs at most $`C\sqrt{Nm}`$, with $`C`$ independent of small $`\kappa`$, by (1) and Cauchy–Schwarz. Then replace the product of the two phase averages by $`|\gamma|^2`$. This costs at most $`C N/\sqrt m`$ by (1), (5). We obtain
```math
              \mathbb E_0[\partial_t F_t|_0]
                    =|\gamma|^2\mathbb E_0 D^2
                             +O(\sqrt{Nm}+N/\sqrt m).
```
The main term is at least $`c(N-2m)`$. Choose $`\kappa`$ sufficiently small, then $`N`$ sufficiently large. Subtracting this derivative from (9) yields
```math
                        |\mathbb E_0 F_0 S_0|\ge c' N.            \qquad\text{(10)}
```

To get a bounded test, (1) and (5) give $`\|F_0\|_4\le C_\kappa`$ by taking eighth moments of the displacement and the errors of the two averages. The imaginary part of the constant product is zero. Clipping $`F_0`$ at a large fixed absolute value $`R`$ thus costs at most $`C_\kappa N/R`$ in (10) by (8). Divide the clipped function by $`R`$. The absolute sum of the observed probability derivatives is at least a constant times $`N`$. At the remaining bounded lengths $`n\ge6`$ the same conclusion with a possibly smaller constant follows by projection onto six positions and [the nonzero derivative](WAVE-TANGENT.md#4-moving-the-step).

Combining with the Taylor remainder proves
```math
                 \|p_n(t)-p_n(0)\|_{\rm TV}\ge c n|t|
                  \qquad(n\ge6,\ n|t|\le c').
```

## 4. A test with vanishing errors on longer records

Suppose $`N|t|\to\infty`$ but $`N t^2\to0`$. Take the same two windows with $`m=\lfloor1/|t|\rfloor`$, now $`o(N)`$. Use the single observable
```math
                              |Z_I(0)-Z_J(0)|.
```
Under the base law it is $`O_{L^2}(m^{-1/2})`$ by (5). Under the perturbed law compare $`Z_I(0)`$ to $`Z_I(t)`$ and $`Z_J(0)`$ to $`e^{-\mathrm i t D}Z_J(t)`$. In each case the error in $`L^2`$ is $`O(|t|\sqrt m)`$ by (1), using $`L_j`$ in the first window and $`L_j-D`$ in the last. By (5) the observable therefore differs from
```math
                         |\gamma|\,|1-e^{-\mathrm i tD}|
```
by $`O_{L^2}(\sqrt{|t|})`$ under the perturbed law. This error is $`o(|t|\sqrt N)`$.

Now $`|tD|\le1`$ with probability tending to one by (1). For every $`\eta>0`$, (2) gives $`\Pr_t(|D|\le\eta\sqrt N)\le C(\eta+N^{-1/2})`$, conditioning on the initial angle and history through time $`m`$. Thus a threshold of $`(N|t|)^{-1/4}|t|\sqrt N`$ for the observable has probability tending to zero of being exceeded under the base law, and tending to one under the perturbation. Indeed the threshold dominates the two root mean square errors and is $`o(|t|\sqrt N)`$. This proves the second line of (2) of [the extrapolation proof](WAVE-HORIZON.md#2-witnesses-and-allocation-of-the-budgets). $`\square`$

## 5. What can be read from both infinite halves?

Equation (5) at zero and summability along dyadic lengths show that from the present and the future the observer can read the initial phase almost surely. By reversal the same holds for the past including the present. Therefore **any** stationary hidden Markov realization of the entire observed law, even without equilibrium, must contain the phase as a measurable function of its present state. The conditional-independence argument is [as for three colors](HALVES.md#1-an-observable-estimator). As there, disjoint halves at every fixed finite gap have a singular joint law against independent halves since they separately recover their endpoint phases, related by one of finitely many maps. The common-variable conclusion for overlapping halves concerns the whole process, not the five-bit constraint alone without equilibrium.

For adjacent disjoint $`n`$-blocks their mutual information is $`\tfrac12\log n+O(1)`$ nats. The [two coding arguments](HALVES.md#3-the-lower-information-bound) apply with the following changes. Equal arcs of count $`\lceil\sqrt n\rceil`$ now have masses bounded by $`C/\lceil\sqrt n\rceil`$, which still gives entropy at least $`\tfrac12\log n-O(1)`$. Use (5) divided by nonzero $`\gamma`$ and then normalize the estimate. For the upper bound, once an initial angle is approximated to $`O(1/\sqrt n)`$, the same sign history preserves that distance under the two isometries. The probabilities are smooth with a positive lower bound. Thus the per-step KL cost is $`O(1/n)`$ without smoothing. Adding or deleting the shared endpoint costs only a bounded amount.

## 6. Prior ingredients

Solutions of the Poisson equation and martingale decompositions for irrational walks with smooth position-dependent probabilities are established tools. See [Czudek and Dolgopyat, Theorem 1.4 and Corollary 1.5](https://www.math.umd.edu/~dolgop/RateOfMixingQPEn.pdf#page=3). Here (4) has a short reversible proof. The point-probability argument in Section 1 is a one-dimensional version of the [Nash inequality method of Diaconis and Saloff-Coste](https://pi.math.cornell.edu/~lsc/papers/Nashfmc.pdf#page=1).

On information about an environment in an observed trajectory compare [Adelman and Enriquez](https://arxiv.org/abs/math/0304091) and [Comets and coauthors](https://arxiv.org/abs/1404.2551), treating independently sampled environments. Our comparison varies a single irrational step and the weights of the whole environment together. The proposed new point is the first-order separation in word length under the constraints of the five-reading problem.
