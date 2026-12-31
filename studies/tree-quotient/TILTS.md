# A second route to the fluctuation identity through Rényi entropy

[A route using eventual agreement](LAW.md) · [Sharp operator norms](../spectral-interval/SHARPNESS.md)

## 1. Endpoint probabilities versus operator norms

Continue with a symmetric finitely supported generating walk with the two-value condition on its full Poisson boundary, and use the support $`X`$ of its heights $`H_g`$, with $`K_g=q^{H_g}`$, boundary law $`\nu`$. There is **no** assumption of eventual agreement or of a lower endpoint. Let $`p_n`$ be the endpoint law of the ordinary walk, and write
```math
            1/2<\alpha<1,\qquad \beta=1-\alpha,\qquad
            a=a_\alpha=(q^\alpha+q^\beta)/(q+1).
```
Then $`\|p_n\|_{1/\alpha}\le a^n`$. We shall study attainment of this rate,
```math
                       \lim_{n\to\infty}\|p_n\|_{1/\alpha}^{1/n}=a.\qquad\text{(1)}
```
Equivalently the asymptotic Rényi entropy of order $`1/\alpha`$ is $`-(\log a)/\beta`$. In the notation of [Golubeva, Pan and Tamuz](https://arxiv.org/abs/2307.15827), this concerns the range of orders between 1 and 2. The lower bound on entropy follows from [the norm of the walk operator](../spectral-interval/SHARPNESS.md#3-the-heights-and-all-the-walk-norms). Equality of the operator norm for one step does not by itself justify (1).

**Theorem.** Reweight the probability of each $`n`$-step path of product $`g`$ in proportion to $`p_n(g)^{1/\alpha-1}`$. Under (1), any fixed block $`w=(s_1,\dots,s_l)`$ read starting after a time uniform in $`\{0,\dots,n-l\}`$ has limiting probability
```math
                 \frac{\prod_i\mu(s_i)}{a^l}\int K_{s_1\cdots s_l}^\beta\,d\nu .\qquad\text{(2)}
```
This limiting label process is unchanged by reversing a block and inverting each letter. In particular for all $`g`$,
```math
                            \int K_g^\alpha\,d\nu=\int K_g^\beta\,d\nu.\qquad\text{(3)}
```
If (1) holds at infinitely many different orders, then for every $`g`$ and integer $`j`$,
```math
                          \nu(H_g=-j)=q^j\nu(H_g=j).
```
An infinite sequence of distinct orders along which the norm rate is attained suffices, even if it accumulates only at an endpoint. Indeed (3) is equality of Laurent polynomials evaluated at $`q^\alpha`$ for each fixed word. The proof of (2) even allows $`-\log\|p_n\|_{1/\alpha}+n\log a=o(n)`$ on a subsequence, taking the same subsequence in its conclusion.

## 2. One finite-time identity

For $`t=\alpha,\beta`$ define the transition from a direction $`x`$ by
```math
                 L_t(x,s)=\mu(s)K_s(x)^t/a,\qquad x\mapsto s^{-1}x .
```
Both normalize since the high steps always have total weight $`1/(q+1)`$. Fix an arbitrary initial direction $`\xi`$. At a walk position $`g`$ use the viewpoint $`x=g^{-1}\xi`$. For any probability $`Q`$ on supported length-$`n`$ paths starting at identity, let $`\lambda`$ be the endpoint law. Let $`D^+`$ be the sum of expected divergences of the conditional forward step laws from $`\mu`$ given the past. Let $`D^-`$ use inverse steps given the endpoint and the part already traversed backwards. Symmetry and the chain rule give
```math
     D^+=D(Q\Vert \mu^{\otimes n}),\qquad D^-=D^++H(\lambda).
```
Indeed, conditional on the endpoint the entropy of the path loses $`H(\lambda)`$, and the sum of the negative logs of step weights is unchanged on reversal.

Replace the forward reference by $`L_\beta`$ at the current viewpoint, and the backward one by $`L_\alpha`$ there. Denote the new sums by $`D^+_\beta,D^-_\alpha`$. For any path the log ratios $`H`$ telescope to $`H_g(\xi)`$ forwards and its negative backwards. Thus
```math
     \alpha D^+_\beta+\beta D^-_\alpha
                   = D(Q\Vert\mu^{\otimes n})+\beta H(\lambda)+n\log a.\qquad\text{(4)}
```
The left side is nonnegative. Minimize the right side in two stages. Conditional on the endpoint take the ordinary bridge. Next minimize $`D(\lambda\Vert p_n)+\beta H(\lambda)`$, which equals
```math
        -\log\|p_n\|_{1/\alpha}+
              \alpha D\left(\lambda\ \Big\Vert
                 \ \frac{p_n^{1/\alpha}}{\sum_g p_n(g)^{1/\alpha}}\right).
```
This proves the bound, identifies the reweighted path law $`Q_n`$ in the theorem and expresses the finite-time gap as the minimum left side of (4). In particular attaining the rate is equivalent to the existence of path laws making both conditional errors sublinear.

## 3. Looking from an interior time

Under (1) each sum on the left of (4) for $`Q_n`$ is $`o(n)`$. By Pinsker's inequality the mean absolute errors in step probabilities at a uniformly sampled time tend to zero. Put $`x_i=Z_i^{-1}\xi`$ along the path, so that $`x_{i+1}=s^{-1}x_i`$ on step $`s`$. Take any weak subsequential limit $`\tau`$ of the averaged laws of $`x_i`$ for $`0\le i< n`$. The same limit holds for $`1\le i\le n`$.

The joint law of the viewpoint and the next label in the limit is $`\tau(dx)L_\beta(x,s)`$. Reading it from the other end gives $`\tau(dx')L_\alpha(x',s^{-1})`$ at $`x'=s^{-1}x`$. This follows by using the conditional error bounds with continuous tests, since the step likelihoods are continuous. Comparing these two descriptions and using $`K_s(sx')=1/K_{s^{-1}}(x')`$ gives
```math
                        (s^{-1})_*\tau=K_{s^{-1}}\tau .
```
Averaging this identity makes $`\tau`$ stationary for the ordinary action. By [uniqueness on the space of heights](../spectral-interval/DIRECTIONS.md#2-what-the-entropy-equality-adds), $`\tau=\nu`$. This is where the entropy of the **full** boundary enters the identification.

For a fixed block length $`l`$ one can replace all the next conditional probabilities by $`L_\beta`$ with vanishing mean error. For example sum the conditional chain divergences for the whole block over possible starting times. Each individual term of $`D^+_\beta`$ appears at most $`l`$ times, then use Pinsker. The product of the replacement probabilities telescopes, proving (2).

Since $`p_n(g^{-1})=p_n(g)`$, the entire reweighted path law is unchanged by inverting the labels in reverse order. A uniform starting time for the block retains this symmetry. Thus (2) gives equality of the $`\beta`$ integrals at $`g`$ and $`g^{-1}`$. Changing variables gives (3). $`\square`$

## 4. An upper bound for the loss

There is also an explicit sufficient condition for (1). Run the transition $`L_t`$ started at $`x\sim\nu`$ and record the group product at time $`n`$. Let $`J_t(n)`$ be its conditional entropy given $`x`$, averaged over $`x`$. Then
```math
        0\le n\log a-\log\|p_n\|_{1/\alpha}\le\beta J_\alpha(n).\qquad\text{(5)}
```

In fact $`L_t`$ preserves $`\nu`$ and reverses to $`L_{1-t}`$ by the change of variables above. Under $`L_t`$ the expected height increment is
```math
                    v_t=(q^t-q^{1-t})/(q^t+q^{1-t}).
```
The density of a path given $`x`$ against the ordinary path law is $`K_g(x)^t/a^n`$. Hence the average conditional path divergence is $`n(tv_t\log q-\log a)`$. The entropy of the label sequence given $`x`$ is its mean negative log ordinary step weight minus this divergence. The first term is common to $`\alpha,\beta`$ by reversal. Conditional on both the product and $`x`$, the path is an ordinary bridge. These bridges for inverse products are reversals of one another, and the product laws for $`\alpha,\beta`$ are inverse images of one another. Subtracting the two conditional label entropies therefore gives
```math
                          J_\beta(n)-J_\alpha(n)=n v_\alpha\log q.
```
In (4) use the conditional path law $`L_\beta`$ for each fixed $`x`$ and average the right side in $`x`$. It becomes $`\beta J_\alpha(n)`$, proving (5).

Sublinear conditional entropy in the direction of positive drift thus suffices. The reverse implication is not needed here. In particular one cannot deduce (1) at a fixed interior order simply by invoking $`J_1(n)=o(n)`$ for ordinary conditioning on the Poisson boundary.
