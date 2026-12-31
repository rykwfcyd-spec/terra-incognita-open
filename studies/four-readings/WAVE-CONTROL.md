# Recovering an approximate angle from five noisy bits

[Exact law](FIVE.md) · [Resources](WAVE-MEMORY.md) · [Longer records](WAVE-HORIZON.md)

Fix any sufficiently small amplitude in [the five-reading construction](FIVE.md). Constants throughout may depend on that fixed choice. Use the two reflections
```math
             T_s\theta=-\theta-s\omega,\qquad
             p_s(\theta)=(1+s a U(\theta))/2,\qquad s=\pm1 .
```
Include the bit rule of sign $`s`$ when acting on bit-angle pairs. Let $`\lambda`$ be the canonical law of the pair, with equal bit masses and common phase density $`\pi`$ relative to normalized Lebesgue measure. This density and the sign probabilities are smooth and bounded above and away from zero.

Consider stationary Markov explanations with TV error at most $`e`$ at five bits and one-step reversal relative entropy at most $`s_0`$. Set $`\epsilon=e+s_0`$. Unless specified otherwise work first under the reversible kernel $`R=(P+P^*)/2`$ of such a candidate. Its stationary distribution is unchanged, its five-bit error is at most $`e+2s_0`$, and the TV distance of its stationary paths of $`n`$ steps from the originals is at most $`\sqrt{n s_0}/2`$. These are the [geometric-mean and entropy path bounds](PROOF.md#small-entropy-production) with four transitions for the observed window.

## 1. One-step errors

There is a measurable angle $`\theta(X)`$ extracted from the full state such that, writing $`x(X)`$ for the conditional mean of the next sign under $`R`$,
```math
 \begin{split}
   \mathbb E |x(X)-aU(\theta(X))|^2 &\le C\epsilon ,
   \\ \mathbb E \mathrm{dist}\big(\theta(Y),T_A\theta(X)\big)^2
                     &\le C\epsilon .                          \qquad\text{(1)}
 \end{split}
```
Here $`A`$ is the sign of the edge $`X,Y`$ and distances are shortest arc lengths. No state count is assumed.

The statistic [in the exact proof](FIVE.md#2-the-statistic-available-at-five) is linear in the observed probabilities, so its excess over the minimum is $`O(\epsilon)`$. Apply the nonnegative decomposition there. The global gap (3) of that proof is at least a positive constant times the squared Euclidean distance to the equality curve, on the whole compact allowed cube. Near the curve this follows from [the transverse Hessian](WAVES.md#4-the-sign-and-equality-set-in-a-bounded-region) and smooth coordinates. Away from it use compactness and strict positivity. Thus the independently sampled triple $`(-Y_-/a,x/a,-Y_+/a)`$ has expected squared distance $`O(\epsilon)`$ to that curve, and $`\mathbb E\sum p_s(X)^2 V_s=O(\epsilon)`$ in the notation of (2) there. Events where either sign probability is below a sufficiently small fixed constant have probability $`O(\epsilon)`$ by the center coordinate estimate. All neighbor values are bounded. Therefore $`\mathbb E\sum V_s=O(\epsilon)`$ as well.

Replace the two sampled values by their conditional means and choose $`\theta(X)`$ to give a nearest point of the equality curve to this mean triple, breaking ties measurably, for instance by least parameter on $`[0,2\pi]`$. The expected squared error stays $`O(\epsilon)`$, also when replacing the two means by the actual samples. This gives the first line of (1), and at a sampled sign $`s`$ the pair of successive predictions is within root mean square $`O(\sqrt\epsilon)`$ of
```math
                     a\big(U(\theta(X)),-U(\theta(X)+s\omega)\big).
```
The same estimate holds on reversal with the pair interchanged. The map of angle to the displayed pair for each fixed $`s`$ has a Lipschitz inverse on its image, by the smooth embedding of $`(U_-,U)`$ with nonzero derivative, shifts and changes of sign. Interchanging the entries corresponds to $`T_s`$. Thus reversal gives the second line of (1).

## 2. Near invariance with the density divided out

Let $`\mu`$ be the projected stationary measure of bit and angle and $`d\nu=d\mu/\pi`$. Use distance one for a bit change in addition to angular distance. For every Lipschitz function $`f`$ and either sign,
```math
       \left|\int(f\circ T_s-f)\,d\nu\right|
            \le C\sqrt\epsilon(\|f\|_\infty+\mathrm{Lip} f). \qquad\text{(2)}
```
Indeed the outgoing stationary mass of that sign projected to the current pair is within $`O(\sqrt\epsilon)`$ in absolute mass of $`p_s\mu`$. Its incoming marginal agrees with the outgoing one. Its actual endpoints are coupled to the reflection with mean error $`O(\sqrt\epsilon)`$ by (1). This proves (2) first with $`p_s\mu`$ in place of $`\nu`$. Apply that estimate to $`f/(\pi p_s)`$ using invariance of this positive denominator under the sign action. This step handles the nonconstant sign probabilities.

The square of the composition of the two actions fixes the bit and rotates through $`4\omega`$ up to sign. Put $`K=\epsilon^{-1/4}`$. By (2), on either bit a rotation by $`j`$ such steps costs at most $`C |j|\sqrt\epsilon`$ against tests with supremum norm and Lipschitz constant at most one. The number $`4\omega/(2\pi)`$ is badly approximable, by factoring a difference of squares as in [the analytic proof](WAVES-NEWTON.md#5-analytic-control-through-one-step). Every turn is within $`C/K`$ of a multiple with $`|j|\le C K`$ by [the two-dimensional lattice argument](MEMORY.md#2-bounded-holes-in-two-lattices). Consequently the error against an arbitrary rotation is $`O(1/K)`$. Average over rotations, and use the change action to compare the bit masses. Multiplying back by $`\pi`$ and using total mass one yields
```math
                          W_1(\mu,\lambda)\le C/K .              \qquad\text{(3)}
```
Here $`W_1`$ is minimum mean transportation distance, equivalently the supremum of errors on tests of Lipschitz constant at most one. On this compact space the equivalence also follows by finite grid approximation and the finite transportation duality.

## 3. Diffusion along the measured signs

For a path of $`n`$ transitions let
```math
             L_n=\sum_{t=0}^{n-1}(-1)^t A_t,\qquad
                    \Theta_n=(-1)^n(\theta(X_0)+\omega L_n).
```
These identities unfold the observed reflections. Under $`R`$,
```math
                 \mathbb E L_n^2\le n,\qquad
          \mathbb E\mathrm{dist}(\theta(X_n),\Theta_n)^2
                                                   \le C n\epsilon.       \qquad\text{(4)}
```
For the second inequality identify an angle with its real unit vector. Use the operator on vector functions $`B f(X)=\mathbb E[T_A f(Y)\mid X]`$, interpreting the angle reflections as orthogonal linear reflections of vectors. This is a self-adjoint contraction by reversal and Jensen. The squared error for unit vectors, accumulated along the path, is $`2\langle f,(I-B^n)f\rangle`$ with $`f(X)`$ the current unit vector. Indeed the product applied to the last vector brings it back by inverse reflections in reverse chronological order. Use $`1-z^n\le n(1-z)`$ on $`[-1,1]`$, (1), and comparability of arc and chord. For the first inequality repeat with the constant unit vector at angle zero and the step angle replaced by $`t`$. This gives $`\mathbb E(1-\cos(t L_n))\le n(1-\cos t)`$. Divide by $`t^2`$ and take $`t\to0`$.

## 4. Controlling smooth functions at a finer scale

The following bound improves on using (3) for shorter records. For each bit let a function $`f`$ of angle satisfy
```math
  \|f\|_\infty\le1,\qquad
        \|f^{(j)}\|_\infty\le C_j n^{j/2}\quad(1\le j\le3)
```
for an integer $`n\ge1`$. Then
```math
               \left|\int f\,d\mu-\int f\,d\lambda\right|
                                                    \le C n\sqrt\epsilon.  \qquad\text{(5)}
```

To prove this, multiply $`f`$ by $`\pi`$ and subtract its uniform mean on each bit separately. For either resulting mean-zero function $`g`$, solve
```math
                         F(\theta+4\omega)-F(\theta)=g(\theta).
```
The sum of the absolute Fourier coefficients of $`F`$ weighted by $`|k|`$ is at most $`Cn`$. In fact for $`0<|k|\le N`$ the distances of $`4k\omega`$ from multiples of $`2\pi`$ are separated from zero and the points from each other at scale $`c/N`$ modulo $`2\pi`$. Thus
```math
              \sum_{0<|k|\le N}
                     \frac{k^2}{|\exp(4\mathrm i k\omega)-1|^2}
                                \le C N^4 .
```
At $`N=\lceil\sqrt n\rceil`$ combine this with the $`L^2`$ norm of $`g`$ by Cauchy–Schwarz. In each higher dyadic band of upper end $`M`$, use instead the band $`L^2`$ norm bounded by $`C n^{3/2}/M^3`$ from three derivatives. The costs $`C n^{3/2}/M`$ sum to $`O(n)`$. This proves the claimed Fourier bound. Use (2) four times on this Lipschitz solution to bound $`\int g\,d\nu`$. For the removed means the two bit masses of $`\nu`$ differ by $`O(\sqrt\epsilon)`$ by (2). Applying the same argument at $`f=1,n=1`$ gives total mass $`1+O(\sqrt\epsilon)`$ for $`\nu`$ since $`\int \pi\,d\nu=1`$. This proves (5).
