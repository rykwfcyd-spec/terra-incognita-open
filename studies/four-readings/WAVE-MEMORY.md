# Sharp hidden resources at the binary five-reading threshold

[Source](FIVE.md) · [Recovery estimates](WAVE-CONTROL.md) · [Extrapolation](WAVE-HORIZON.md)

For any fixed sufficiently small positive amplitude in [the binary five-bit construction](FIVE.md), use the same two budgets as in [the extrapolation theorem](WAVE-HORIZON.md). Write $`\epsilon=e+s`$ for allowed five-bit TV error plus allowed one-step reversal relative entropy. Mixing means worst-start TV at threshold $`1/4`$ ignoring null sets, and $`I(n)`$ is the stationary internal mutual information at lag $`n`$ in nats.

**Theorem.** Uniformly in the division of sufficiently small positive $`\epsilon`$,
```math
\begin{split}
   K&=\epsilon^{-1/4},\qquad T=K^2,
   \\ \min|\mathcal S|&\asymp K,\qquad
                   \inf t_{\rm mix}\asymp T,
   \\ \inf I(n)&=\big(\log K-\tfrac12\log(1+n)\big)_++O(1)
                                      \qquad(n\ge0).
\end{split}                                                       \qquad\text{(1)}
```
A single finite chain at each budget attains all three upper bounds, including the whole information curve. The lower bounds allow arbitrary state spaces. In particular there is no penalty in these orders for requiring an exact match of the five-bit probabilities while allowing small positive dissipation.

This is the same resource profile as in [the twelve-symbol four-reading example](MEMORY.md). Here every sign probability depends on the angle and the angle moves by a reflection. In addition $`T`$ is exactly the order of [the observation horizon](WAVE-HORIZON.md).

## 1. Lower bounds

Use the reversible comparison, recovered angle $`\theta(X)`$ and signed displacement $`L_n`$ from [the angle estimates](WAVE-CONTROL.md). Couple the initial angle to one with the exact smooth positive density $`\pi`$ at expected arc cost $`C/K`$ by (3) there. Make the coupling conditionally on the initial state independently of future steps. Let $`D`$ index this new angle among $`M=\lfloor K\rfloor`$ equal arcs. Its entropy is at least $`\log K-O(1)`$ since each probability is at most $`C/M`$.

For $`0\le n\le T`$, [the diffusive estimates](WAVE-CONTROL.md#3-diffusion-along-the-measured-signs) show that $`L_n`$ has second moment at most $`n`$ and that recovering the original angle from the last by the inverse of
```math
                     \theta\mapsto(-1)^n(\theta+\omega L_n)
```
costs mean distance at most $`C\sqrt{n\epsilon}\le C/K`$. Send $`L_n`$ at entropy cost at most $`\tfrac12\log(1+n)+C`$ by comparison with probabilities proportional to $`\exp(-l^2/(1+n))`$ on the integers. Then the shortest signed bin offset from the inferred angle to $`D`$ has bounded mean absolute value and therefore bounded entropy by comparison with a two-sided geometric law. This gives the stated bound on $`H(D\mid X_n)`$ in the reversible comparison.

In the actual process couple the initial and final states to those of the comparison, with failure probability at most $`\sqrt{ns}/2\le C/K`$. On success use the same auxiliary bin draw. Revealing the success bit and allowing the whole $`\log M`$ on failure adds at most $`\log 2+O(K^{-1}\log M)`$ to the conditional entropy bound. The success contribution is bounded by the original averaged conditional entropy, by conditioning on the bit in the comparison law. Data processing from $`X_0`$ to $`D`$ proves the lower bound on $`I(n)`$. For $`n>T`$ use nonnegativity. At $`n=0`$ use $`I(0)\le\log|\mathcal S|`$ for a finite space.

For the mixing lower bound fix a small constant $`\eta>0`$ and choose $`1\le k\le\eta K`$ with $`|\exp(\mathrm i k\omega)-1|\le C_\eta/K`$ by the pigeonhole principle. Necessarily $`k\to\infty`$ by irrationality. The test $`f(X)=\cos(k\theta(X))`$ has variance at least $`1/4`$ for sufficiently small $`\eta`$ and large $`K`$. Indeed under the smooth reference density its variance tends to $`1/2`$, and (3) of the angle estimates costs $`O(k/K)`$ in each moment. Under either reflection it changes by $`O_\eta(1/K)`$ on the exact angle. By the squared one-step errors (1) there,
```math
                       \mathbb E_R(f(X_1)-f(X_0))^2
                     \le C_\eta(K^{-2}+k^2\epsilon)\le C'_\eta/K^2.
```
Self-adjointness multiplies this upper bound by at most $`n`$ after $`n`$ steps. At $`n=\lfloor c_\eta T\rfloor`$ for small fixed $`c_\eta`$, the endpoint covariance remains bounded below by a positive constant. It changes by $`O(1/K)`$ on returning to the original process by path TV. This implies $`t_{\rm mix}\ge cT`$, since after each multiple of $`t_{\rm mix}`$ the oscillation of a bounded test contracts by at least a factor two by the triangle inequality for rows.

## 2. Two rational steps and positive edge weights

For the construction take a large scale $`K`$ first, later a sufficiently large constant times $`\epsilon^{-1/4}`$. We need two rational approximations $`\omega_b=2\pi p_b/q_b`$ on opposite sides of $`\omega`$, in lowest terms, satisfying
```math
                   q_b\asymp K,\qquad q_b\text{ odd},\qquad
                    |\delta_b|=|\omega_b-\omega|\asymp K^{-2}.
```
For example take $`P+Q\sqrt2`$ equal in turn to $`(1+\sqrt2)(3+2\sqrt2)^j`$ and $`(2+\sqrt2)(3+2\sqrt2)^j`$ with $`(3+2\sqrt2)^j\asymp K`$. They have norms $`-1`$ and $`2`$, odd $`Q`$ and relatively prime coefficients. Reduce $`P/(5Q)`$, losing at most a factor five in its denominator. Factoring the norms proves the bounds. Choose positive weights $`\lambda_b`$ summing to one with $`\sum\lambda_b\delta_b=0`$.

Let $`\Gamma_b`$ be the uniform angle grid of order $`q_b`$. For either sign $`d`$ put
```math
  W_d(\theta)=\pi(\theta)p_d(\theta),\qquad
  W_{d,b}(\theta)=W_d(\theta+d\delta_b/2),\qquad
  \pi_b=W_{+,b}+W_{-,b}.
```
As in [the step deformation](WAVE-TANGENT.md#4-moving-the-step), each new weight is invariant under $`\theta\mapsto-\theta-d\omega_b`$. On bit times grid take a fair bit, grid mass proportional to $`\pi_b`$, and choose the sign with probability $`W_{d,b}/\pi_b`$, applying the new reflection and usual bit rule. This is reversible. Mix these two chains disjointly with probabilities $`\lambda_b`$, retaining the grid index, and call the transition $`P`$.

Each component is one path of $`2q_b`$ states with a loop at each end. Indeed the product of its two involutions flips the bit and translates by $`2\omega_b`$ up to sign, so oddness makes it transitive. The stay involution has one fixed angle by oddness, hence one loop at each bit. The change involution has none. The connected graph has two destinations per vertex including loops, proving the assertion. Its unnormalized vertex masses and edge weights are bounded above and below by fixed positive constants, so the [finite path estimates](WAVE-DETECTION.md#1-a-walk-observed-on-the-integers) apply.

The stationary five-bit law under $`P`$ has TV error $`O(K^{-4})`$. For a prescribed word and grid its probability is a ratio of grid averages of smooth functions of initial angle and step perturbation. Use the initial $`\pi_b`$ times the product of the successive prescribed probabilities, with the appropriate first bit, divided by the average of $`\pi_b`$. These averages differ from their circle integrals by $`O(q_b^{-4})`$ uniformly, since four bounded derivatives give Fourier coefficients $`O(|k|^{-4})`$ and only multiples of $`q_b`$ survive the discrepancy. The integrals depend smoothly on the step near zero with bounded second derivative. The linear terms cancel under $`\sum\lambda_b\delta_b=0`$.

## 3. Switching the grid without spoiling the error

We need a reversible step $`S`$ leaving the bit fixed and choosing a new grid index independently with law $`\lambda`$. Couple an angle $`y`$ of density $`\pi`$ to each grid as follows. First round to the two bracketing grid points, with conditional mean displacement zero in a short lift. At a given grid point $`x`$ this gives mass
```math
                       \pi(x)/q_b+O(q_b^{-3}).
```
Indeed the rounding weight as a function of $`y`$ is triangular and symmetric about $`x`$. Taylor expand the density there. The desired mass proportional to $`\pi_b`$ differs from this by $`O(K^{-3})`$ per point, using $`|\delta_b|\le C/K^2`$ and the grid average bound. Apply a further coupling on the finite grid with probability $`O(K^{-2})`$ of changing the rounded point, for example by keeping the common mass and redistributing the remainder. Denote the resulting conditional draw given $`y`$ by $`H_b(y)`$.

In stationarity first choose a common $`y`$ and a fair bit, then draw two independent marked grid points given $`y`$, each with grid index probabilities $`\lambda_b`$ and within-grid draw $`H_b(y)`$. The conditional law of the second marked point given the first, preserving the bit, defines $`S`$. This gives the required exact margins and reversibility. The new grid label is independent of the starting state. The continuous point only defines entries of a finite matrix.

Set $`T=K^2`$ and run
```math
             J P J,\qquad J=(1-1/T)I+S/T .
```
This is reversible with the same stationary distribution, and only the middle step can alter the bit. In four transitions the probability of at least two uses of $`S`$ is $`O(K^{-4})`$. Given none, we have the law of Section 2. Given exactly one specified use, the word error is $`O(K^{-2})`$, as follows.

At that location, condition on the common bit and continuous $`y`$. The prefix and suffix have independent marked endpoints with the law just constructed. In the prefix use the reversed reference grid chain, in the suffix the forward one. A letter at the switching point is already fixed by the common bit since the switch preserves it. Given the bit, the probabilities of the respective prescribed partial words at the grid points are restrictions of smooth functions with two bounded derivatives. Replacing $`\omega_b`$ and its weights by the target ones costs $`O(K^{-2})`$ uniformly since the number of steps is bounded. For each side the conditional mean rounding and bounded displacement before correction cost $`O(K^{-2})`$ by Taylor expansion. The extra rounding correction costs $`O(K^{-2})`$ in the average over $`y`$ by its total changed mass. Thus integrating the product agrees to that order with using the same true angle $`y`$ on both sides. The latter gives exactly the target by conditional independence and reversibility. Since the single switch has probability $`O(K^{-2})`$, total error remains $`O(K^{-4})`$.

## 4. Mixing, information and exact correction

At $`C T`$ steps for sufficiently large fixed $`C`$ the event of exactly one switch in the first half and none later has probability bounded below by a constant. It gives an independent new index with probabilities $`\lambda_b`$. After the switch at least a sufficiently large multiple of $`q_b^2`$ ordinary steps remain for the [minorization after (3)](WAVE-DETECTION.md#1-a-walk-observed-on-the-integers). Thus every row dominates a fixed fraction of stationarity at that time. Repetition gives the upper bound on mixing.

For $`1\le n\le T`$ reveal the pattern of uses of $`S`$ among the $`2n`$ opportunities. This is independent of the initial state. Given the pattern the law at every intermediate point is stationary. With $`j`$ uses a longest run of $`P`$ has length $`l\ge n/(j+1)`$. Across this run the initial entropy is at most $`\log K+C`$. By (3) of the same path estimates, each transition probability after $`l`$ steps is at most $`C'(1+l)^{-1/2}`$, since $`l\le T`$ and $`q_b\asymp K`$. Thus the conditional entropy of its end is at least $`\tfrac12\log(1+l)-C''`$. Data processing bounds the endpoint information by the difference. Averaging and using $`\mathbb E j\le2`$ gives the upper bound in (1). At $`n=0`$ use the state count, and beyond $`T`$ use monotonicity.

Choose the constant multiplier in $`K`$ large enough to give any prescribed small constant times $`\epsilon`$ as the error. For $`e\ge s`$ use the reversible example. Otherwise apply [the exact correction](REPAIR.md#3-exact-correction-by-short-visits-to-a-finite-register), since all 32 words have positive probability. This gives zero observation error, reversal cost at most $`s`$, at most 16 extra states, a constant factor for mixing and bounded additive information cost uniformly in the lag. This proves (1). $`\square`$

The two-grid cancellation and occasional changes of grid are adapted from [the earlier torus estimates](MEMORY.md). The edge translation maintains detailed balance despite nonuniform probabilities. The invariant law correction in Section 3 is needed because the actual grid measures here are not uniform. No optimal constants or uniformity as the fixed amplitude itself tends to zero are asserted.
