# The sharp extrapolation law at the five-bit threshold

[Exact binary theorem](FIVE.md) · [Stability of the angle](WAVE-CONTROL.md) · [Tangent](WAVE-TANGENT.md) · [Detection](WAVE-DETECTION.md)

Fix a sufficiently small positive amplitude in [the five-bit law](FIVE.md). Write $`p_n^*`$ for its distribution of $`n`$ consecutive bits. Let $`D_n(e,s)`$ be the supremum of $`\|p_n-p_n^*\|_{\rm TV}`$ over stationary hidden Markov processes with five-bit TV error at most $`e`$ and one-step reversal relative entropy at most $`s`$. Put $`\epsilon=e+s`$.

**Theorem.** For all sufficiently small positive $`\epsilon`$ and all $`n\ge6`$, uniformly over the division into the two budgets,
```math
                    D_n(e,s)\asymp\min\{1,n\sqrt\epsilon\}.        \qquad\text{(1)}
```
Moreover $`D_n(e,s)\to1`$ if $`n\sqrt\epsilon\to\infty`$. Both assertions hold also for the supremum over **finite** chains. In particular the worst-case error vanishes exactly when $`n\sqrt\epsilon\to0`$.

The scale $`\epsilon^{-1/2}`$ also describes [the fastest possible worst-start mixing time](WAVE-MEMORY.md). Here the observed word itself permits measuring the displacement of the angle. This gives stronger instability at long times than for the [four-bit path](HORIZON.md).

## 1. Upper bound for all candidates

Use the [reversible comparison and recovered angle](WAVE-CONTROL.md). It costs $`O(\sqrt{n s})`$ in TV to pass to the comparison process. First start the exact reference sign dynamics with the comparison's projected initial law $`\mu`$. Compare the joint distributions of that initial bit-angle pair and the next $`n-1`$ observed signs. At step $`t`$ and the given initial pair and past signs the reference uses sign probabilities $`p_\pm(\Theta_t)`$, bounded away from zero and one. Under the comparison chain, if the full state $`X_t`$ is supplied as well, the sign probabilities are $`(1\pm x(X_t))/2`$. By the one-step estimate and [the diffusive comparison](WAVE-CONTROL.md#3-diffusion-along-the-measured-signs),
```math
                 \mathbb E |x(X_t)-a U(\Theta_t)|^2
                                              \le C(1+t)\epsilon .
```
Relative entropy of the two binary choices is at most the chi-squared divergence, bounded by a constant times this squared error pointwise. Use convexity when removing the extra state information. The chain rule sums the expectation to $`O(n^2\epsilon)`$, so Pinsker gives TV error $`O(n\sqrt\epsilon)`$.

To replace $`\mu`$ by the actual reference initial distribution $`\lambda`$, take any observed word test bounded by one and write $`f(i,\theta)`$ for its expectation in the exact dynamics started there. Its first three derivatives in $`\theta`$ are bounded respectively by $`C\sqrt n,Cn,C n^{3/2}`$. Indeed for any fixed observed history the current angle depends on its initial value with slope $`\pm1`$. Each of the first three derivatives of the log conditional word probability is a sum of bounded increments. The first derivative is a sum of martingale differences under the conditional word law, so its second and fourth moments are $`O(n)`$ and $`O(n^2)`$ by the elementary expansion in [the path detection proof](DETECTION.md#2-a-change-invisible-to-first-order-until-reading-five). The second and third log derivatives are bounded by $`Cn`$. The identities for the first three derivatives of an exponential give the asserted bounds by averaging, including the cubic and mixed terms. Apply [the Fourier estimate](WAVE-CONTROL.md#4-controlling-smooth-functions-at-a-finer-scale) to $`f`$. This costs another $`O(n\sqrt\epsilon)`$, proving the upper bound.

## 2. Witnesses and allocation of the budgets

The [smooth family](WAVE-TANGENT.md) perturbs the angular step by $`t`$ with five-bit error $`O(t^2)`$. For its stationary word laws $`p_n(t)`$ the [detection proof](WAVE-DETECTION.md) gives
```math
 \begin{split}
   \|p_n(t)-p_n(0)\|_{\rm TV}&\ge c n|t|
                   &&(n\ge6,\ n|t|\le c'),
   \\ \|p_n(t)-p_n(0)\|_{\rm TV}&\longrightarrow1
                   &&(n|t|\to\infty,\ n t^2\to0).
 \end{split}                                                      \qquad\text{(2)}
```
Take $`t=c_0\sqrt\epsilon`$ for a sufficiently small fixed $`c_0>0`$ so the five-bit error is at most $`c_1\epsilon/2`$ with $`c_1`$ as small as needed. For any prescribed finite length the witnesses can be made finite and reversible with additional word error at most $`\epsilon^2`$. Here is a direct construction. Partition the circle into increasingly short arcs, keeping the bit. Give the cells their exact stationary masses and use the exact edge flows between cells to define a finite kernel. This preserves reversibility. For each fixed word the probability given the starting state is continuous in the angle by the finite-step formulas. The finite word recursion with the cell projection uniformly approximates the exact recursion for that word. Indeed conditional averaging within a cell has norm one and its error on each continuous function tends uniformly to zero. Induct on suffixes, using that each displayed-bit mask is constant on each cell. Only finitely many words are being matched at each chosen length, so the specified TV accuracy is achievable. No bound on the size of these particular finite witnesses is needed here.

If $`e\ge s`$ use the finite reversible chain with $`c_1\le1/2`$. If $`s>e`$, use [the finite correction](REPAIR.md#3-exact-correction-by-short-visits-to-a-finite-register) to match the five-bit law exactly. Its reversal cost is at most $`C_p c_1\epsilon`$, hence at most $`s`$ for small enough fixed $`c_1`$. Correction visits have stationary mass $`O(\epsilon)`$ and the per-step restart probability from the original chain is $`O(\epsilon)`$. This changes word laws by at most $`O(n\epsilon)`$, negligible in the first line of (2). For longer records project onto the first $`\lfloor c'/|t|\rfloor`$ letters for a positive constant lower bound. For the limit one project first onto
```math
                      n'=\min(n,\lfloor\epsilon^{-3/4}\rfloor).
```
Then $`n'|t|\to\infty`$ and $`n'\epsilon\to0`$. Apply the second line of (2) and the same correction estimate. This proves (1) and the limit, given the two linked proofs. $`\square`$

## 3. Comparison

The input is the five-bit law. The bounds apply to **whole distributions** of longer strings. For comparisons with approximate bisimulation, synchronization of a known source and minimax next-symbol prediction, see [the discussion for four bits](DETECTION.md#6-what-is-being-compared). The five-bit construction has a different exponent and a different detection mechanism. Which other rates can occur remains open.
