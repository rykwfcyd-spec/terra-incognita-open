# When stored information and steady entropy production can replace each other

[Equilibrium theorem](PROOF.md) · [Overview](README.md)

## 1. Three budgets

Consider a stationary finite continuous-time Markov chain with rates $`k_{ij}`$, positive stationary probabilities $`\pi_i`$, and fluxes $`a_{ij}=\pi_i k_{ij}`$ for $`i\ne j`$. The state count is allowed to grow with the budget. Require a bound on its **stationary** entropy production rate, in nats per time,
```math
 \sigma_*=\sum_{i\lt j}(a_{ij}-a_{ji})\log(a_{ij}/a_{ji})\le \sigma .
```
Zero pairs contribute zero. A one-way edge of positive flux costs infinity, so it is excluded at each finite budget. This is a statement about ordinary time reversal of the stated chain. No work or heat units need be assigned. In particular, we do not charge the construction or resetting of an external measuring device.

As in the [equilibrium problem](PROOF.md#1-two-extreme-budgets-give-the-same-constant), the unknown lag lies in a fixed interval $`[a,B]`$ with $`0<a<B`$. Put $`L=B-a`$. At time zero draw a reading $`S`$ using only the current state and fresh randomness. At time $`t`$ give the estimator $`S`$ and the entire final state. Use the worst mean squared error over the interval and take the infimum over chains, encoders and estimators. Let $`M`$ tend to infinity through integers, $`K=\log M`$. The rate budget $`\sigma`$ can be any nonnegative finite number depending on $`M`$.

- With **mutual information** $`I(S;X_0)\le K`$, the optimal risk satisfies
```math
    R_{\rm info}(K,\sigma)\sim
         \frac{2B^2}{K+B\sigma}+\frac{L^2}{2\pi e M^2}.        \qquad\text{(1)}
```
- With **at most $`M`$ messages** at the first reading,
```math
    R_{\rm msg}(K,\sigma)\sim
         \frac{2B^2}{K+B\sigma}+\frac{L^2}{12 M^2}.           \qquad\text{(2)}
```
- With **at most $`M`$ internal states** and the two states read exactly, even requiring the uniform stationary law,
```math
    R_{\rm states}(K,\sigma)\sim\frac{2B^2}{K+B\sigma}
        \qquad\text{if }B\sigma=o(M).                        \qquad\text{(3)}
```

Each equivalent is a relative statement about the **whole** right side. It is not a two-term expansion when one term is negligible. The distinction between (1) and (2) matters when $`\sigma`$ is comparable to or larger than $`M^2`$. At that scale (3) is **not** claimed. The second terms in (1) and (2) are the classical scalar coding constants. The issue here is whether the motion error and the coding error have to be **added** when they are comparable.

## 2. A lower bound at any rate

Write $`P_s`$ for the transition semigroup, $`G`$ for its generator acting on functions and $`\rho`$ for the reading law. For the joint state $`(S,X_s)`$ let $`p_i(s)`$ be the density at $`i`$ relative to $`\rho\otimes\pi`$, a function of $`S`$. Suppress the argument $`S`$ and include integration over $`\rho`$ in the brackets below. Set
```math
 H(s)=I(S;X_s)=\int\sum_i \pi_i p_i(s)\log p_i(s)\,d\rho .
```
Each density is bounded by $`1/\pi_i`$, even with a continuous reading. We may omit any stationary component where the density is identically zero at the reading. On other components $`p_i(s)>0`$ for $`s>0`$. All entropy calculations can first be made with strictly positive initial density $`(p_i(0)+\epsilon)/(1+\epsilon)`$. Alternatively on compact positive time intervals, the ratios of densities inside a component are uniformly bounded since the transition matrices there have strictly positive entries. Zero rows of an entire component contribute zero.

For a bounded estimate $`g=g(S,X_t)`$ write $`m(t)=\mathbb E_t g`$. For fixed $`t`$ set $`u_i(s)=(P_{t-s}g)_i`$ and $`V(s)=\int\sum_i\pi_i p_i(s) u_i(s)^2\,d\rho`$. Use $`x=a_{ij},y=a_{ji}`$ on an edge $`i<j`$. Direct forward and backward differentiation gives
```math
 \begin{aligned}
 m'(t)&=\int\sum_{i\lt j}(xp_i-yp_j)(u_j-u_i)\,d\rho,
 \\ V'(s)&=\int\sum_{i\lt j}(xp_i+yp_j)(u_j-u_i)^2\,d\rho,
 \\ \sigma_*-H'(s)&=\int\sum_{i\lt j}(xp_i-yp_j)
                                    \log\frac{xp_i}{yp_j}\,d\rho .
 \end{aligned}                                               \qquad\text{(4)}
```
In the last line the log flux ratio separates into the stationary log ratio, whose coefficient integrates to $`x-y`$, and the log density ratio giving $`-H'`$. This explains how a stationary system with no net entropy change acquires a cost from the information lost about its initial reading.

Cauchy–Schwarz and $`(v-w)\log(v/w)\ge2(v-w)^2/(v+w)`$ give $`2|m'(t)|^2\le(\sigma_*-H'(s))V'(s)`$. Integrating as in the [partition bound](../occupation-clock/PRECISION.md#2-an-information-bound-for-a-time-measurement) yields
```math
 2 |m'(t)|^2\sum_{[c,d]\in\mathcal P}
       \frac{(d-c)^2}{(d-c)\sigma_*+H(c)-H(d)}
 \le \mathbb E\mathrm{Var}(g\mid S,X_0)
 \le \mathrm{Var}_t(g) .                               \qquad\text{(5)}
```
Here $`\mathcal P`$ partitions $`[0,t]`$. In particular for worst risk $`R`$ one has $`|m'(t)|\le\sqrt{R(K+t\sigma)/(2t^2)}`$. As throughout, we can clip the estimate to $`[a,B]`$. Integrate from $`B-K^{-1/4}`$ to $`B`$. Using the two biases bounded by $`\sqrt R`$ shows
```math
 R\ \ge\ (1-o(1))\,2B^2/(K+B\sigma).                         \qquad\text{(6)}
```
It suffices to consider sequences with $`R=O(1/K)`$, since any larger multiples along a subsequence already satisfy the bound. Formula (6) suffices when $`\sigma=O(K)`$. It misses a contribution at very large rates.

## 3. How much estimation error is in the path fluctuations?

The following argument uses a stationary perturbation of the edge currents. The choice of perturbation is classical, see [Shiraishi, equations (24)–(29)](https://arxiv.org/pdf/2106.11634#page=6). What we need is a bound on its **difference** from a time perturbation for a statistic remembering the start.

On each occupied directed edge put $`c_{ij}=(a_{ij}-a_{ji})/(a_{ij}+a_{ji})`$. Replace $`k_{ij}`$ by $`k_{ij}(1+\theta c_{ij})`$ for small real $`\theta`$, with the usual change on the diagonal. Stationarity of $`\pi`$ is unchanged because every net flux is multiplied by $`1+\theta`$. The path score at $`\theta=0`$ in a stationary interval $`[d,d+b]`$ is
```math
 Z_{d,b}=\sum_{\text{jumps }i\to j} c_{ij}
             -\int_d^{d+b}\sum_{j\ne X_s}k_{X_s j} c_{X_s j}\,ds .
```
It has mean zero and
```math
 \mathbb E Z_{d,b}^2=b\sum_{i\lt j}\frac{(x-y)^2}{x+y}
                      \le b\sigma_*/2 .                      \qquad\text{(7)}
```
Indeed it is a sum of compensated jump counts, or one may differentiate the elementary path likelihood. Its conditional expectation given the state at the **end** of the interval is zero as well, by differentiating the unchanged terminal distribution. All these differentiations are for a fixed finite chain. Bounded rates on it and a Poisson count bound justify the moment identities.

Let $`A`$ be the derivative of the generator under this perturbation. The residual $`G-A`$ has **equal** fluxes $`h_{ij}=2xy/(x+y)`$ in the two directions. By differentiating the transition law with the initial reading kernel held fixed, for the statistic $`g`$ at a lag $`t`$ we get
```math
 \mathbb E_t[(g-t)Z_{0,t}]
 =\int_0^t\int\sum_i\pi_i p_i(s)(Au(s))_i\,d\rho\,ds.
```
Replacing $`A`$ by $`G`$ gives $`tm'(t)`$. The difference is bounded in absolute value by
```math
 \sqrt{V(t)-V(0)}
 \left(\int_0^t\int\sum_{i\lt j}
        \frac{h_{ij}^2(p_i-p_j)^2}{xp_i+yp_j}\,d\rho\,ds\right)^{1/2}
 \le 2\sqrt{K R}.                                             \qquad\text{(8)}
```

For the last step, write $`\ell(v,w)=v\log(v/w)-v+w`$. Stationarity cancels the linear terms to give
```math
 -H'(s)=\int\sum_{i\lt j}\big[x\ell(p_i,p_j)+y\ell(p_j,p_i)\big]\,d\rho .
```
Taylor's integral remainder gives $`\ell(v,w)\ge(v-w)^2/[2(v+w)]`$. Also $`h_{ij}\le2\min(x,y)`$ gives $`h_{ij}^2/(xp_i+yp_j)\le 2(x+y)/(p_i+p_j)`$. This proves (8). In particular when $`KR=o(1)`$ this single path score captures the time response to an additive error tending to zero, even for a very complicated encoder. A stationary current perturbation need not reproduce the time response exactly at a finite budget.

## 4. Subtracting a fluctuation while the start time is hidden

Suppose $`\sigma/K\to\infty`$. We need consider only $`R=O(1/\sigma+M^{-2})`$, and hence $`KR=o(1)`$. Any proposed violation of the lower bounds in (1) or (2) would satisfy this condition.

Sample a whole stationary path $`\mathcal X`$ over $`[0,L+B]`$. Independently choose a time $`U`$ uniform on $`[0,L]`$. Generate $`S`$ from $`X_U`$ by the given encoder, using fresh randomness. Think of estimating **where the first reading was taken**. Even revealing this entire path in the auxiliary experiment gives
```math
 I(U;\mathcal X,S)=I(S;U\mid\mathcal X)
         =I(S;X_U)-I(S;\mathcal X)\le K.                      \qquad\text{(9)}
```
Only the reading ties the independent choice of $`U`$ to the path. This use of the path is for a lower bound. It is unavailable to the actual two-reading clock.

### A coarse location can be supplied at negligible cost

Divide $`[0,L]`$ into $`q=\lceil K^{1/4}\rceil`$ bins of length $`h=L/q`$ and denote the true bin by $`J`$. The estimate $`B-g(S,X_B)`$ has mean squared error at most $`R`$ for $`U`$, since $`B-U\in[a,B]`$. Rounding it to its bin after clipping gives a bin error probability at most
```math
 p\le 2q\epsilon/L+R/\epsilon^2,\qquad \epsilon=K^{-3/8}.
```
The first term bounds proximity to a bin boundary. Thus $`p=O(K^{-1/8})`$. Revealing $`J`$ costs at most $`H(J\mid\mathcal X,S)\le h_2(p)+p\log q=o(1)`$ nats, by first recording whether the bin was guessed correctly. Here $`h_2`$ denotes binary entropy in nats.

For a known bin with left end $`d`$ use a new final reading at $`d+B`$. Given $`U`$ in this bin, the lag $`t=d+B-U`$ lies in $`[B-h,B]`$. Use the score for the **whole bin-based interval** $`[d,d+B]`$, computable from the path and bin alone. The part before $`U`$ has zero correlation with $`g(S,X_{d+B})-t`$, by conditional independence at $`X_U`$ and the zero conditional mean from (7). The rest obeys (8). Consequently
```math
 \begin{aligned}
 \mathbb E\big[(g(S,X_{d+B})-t)Z_{d,B}\big]
   &=h^{-1}\int_{B-h}^B t m'(t)\,dt+O(\sqrt{KR})
   \\ &=B+O(h+\sqrt R/h+\sqrt{KR})=B+o(1).
 \end{aligned}                                               \qquad\text{(10)}
```
The second line integrates the derivative of the bias by parts, using only its supremum bound. It holds in each bin. The path law in a bin is still the stationary path law since the bin was chosen independently.

The following estimate of $`U`$ uses the path, $`S`$ and the bin, with no access to the true location within the bin,
```math
 W=d+B-g(S,X_{d+B})+\frac2\sigma Z_{d,B}.
```
By (7) and (10) its risk satisfies
```math
 \mathbb E(W-U)^2\le R-\frac{2B-o(1)}{\sigma}.                 \qquad\text{(11)}
```
The sign here is important. The score subtracts a predictable component of the error once the auxiliary path is supplied. Getting the lag near $`B`$ in **every** bin makes the amount removed correspond to $`B`$, while the full interval of possible locations still has length $`L`$.

### The coding cost remains

Under the information budget, (9) and the bin estimate give $`I(U;W)\le K+o(1)`$. The scalar Shannon lower bound gives
```math
 \mathbb E(W-U)^2\ge \frac{L^2}{2\pi e}\exp(-2K-o(1)).
```
Indeed the differential entropy of $`U`$ is $`\log L`$. Its conditional entropy given $`W`$ is at most the entropy of a centered Gaussian with second moment $`\mathbb E(W-U)^2`$, by translating by $`W`$, the Gaussian entropy maximum and Jensen. Equivalently compare the conditional laws directly to those Gaussian translates by relative entropy.

For the message budget the sharper scalar bound still holds after revealing the bin. On the event the bin was guessed correctly, $`W`$ agrees with a reconstruction obtained by using the **guessed** bin. For each fixed path this reconstruction has at most $`M`$ values since its only other input is the message. If the probability of correct guessing for that path is $`z`$, the unnormalized squared loss on success, conditional on the path, is at least $`L^2z^3/(12 M^2)`$. To see this, the subdensity of $`U`$ on success at any one reconstruction value is bounded by $`1/L`$, even with a randomized encoder. For mass $`w`$ the smallest integral of squared distance to that value is at least $`L^2 w^3/12`$, by filling the interval of length $`Lw`$ centered there at density $`1/L`$. Sum over the values and use convexity. Average over paths using $`\mathbb E z=1-o(1)`$. This gives
```math
 \mathbb E(W-U)^2\ge (1-o(1))L^2/(12 M^2).
```

Together with (11) these give the **sum** of the required terms when $`\sigma/K\to\infty`$. Here $`2B^2/(K+B\sigma)\sim 2B/\sigma`$. Along subsequences with $`\sigma/K`$ bounded, (6) already suffices. Passing to subsequences proves the lower bounds in (1)–(3) without a regularity assumption on how the budgets grow.

## 5. A reversible clock and a rotating clock

Use a uniform cycle of $`n\ge3`$ evenly spaced states on a circle of circumference $`T`$ in time units. Set the mesh $`d=T/n`$. When $`\sigma>0`$ take constant forward and backward jump rates $`k_+,k_-`$ satisfying
```math
 k_+-k_-=1/d,\qquad \log(k_+/k_-)=\sigma d .
```
Both are positive. The stationary entropy production rate equals exactly $`\sigma`$. The unwrapped displacement is $`t+E_t`$, with centered noise having
```math
 \mathbb E E_t^2=v t,\quad v=d\coth(\sigma d/2),\qquad
 \mathbb E E_t^4=3(vt)^2+d^2 v t.
```
These formulas follow from two independent Poisson counts. In particular if $`\sigma d\to0`$ then $`v\sim 2/\sigma`$.

### When the costs are comparable to the logarithm of the state count

Suppose $`\sigma=O(K)`$. If $`\sigma\le K^{2/3}`$ just use the [finite equilibrium construction](PROOF.md#5-a-finite-uniform-chain-within-the-budget), attaining the claimed equivalent. Otherwise use a cycle with $`n=\lceil K^3\rceil`$ and $`T=3B`$, independently of a uniform equilibrium clock on at most $`\lfloor M/n\rfloor`$ states. This leaves the equilibrium clock log budget $`K-O(\log K)`$. The product chain is uniform, and its entropy production rate is the sum, here $`\sigma`$. Both states together fit into $`M`$ messages.

Read the cycle displacement modulo $`3B`$ in $`[-B,2B)`$. It agrees with $`t+E_t`$ except on an event of probability $`O_B(\sigma^{-2})=o(1/K)`$ by the fourth moment. Combine the equilibrium estimator with weight $`K/(K+B\sigma)`$ and this cycle estimate with the remaining weight. Clip the result to $`[a,B]`$. On the successful event the squared error is bounded by that of the unwrapped combination. In the unconditional expectation of the latter the cross term vanishes by independence and centering of $`E_t`$, even if the equilibrium estimate is biased. The worst risk is at most
```math
 (1+o(1))\left[
 \left(\frac K{K+B\sigma}\right)^2\frac{2B^2}{K}
 +\left(\frac{B\sigma}{K+B\sigma}\right)^2\frac{2B}{\sigma}
 \right]+o(1/K).
```
The bracket equals $`2B^2/(K+B\sigma)`$.

If $`\sigma/K\to\infty`$ and $`B\sigma=o(M)`$, for (3) simply take the cycle alone with $`n=M`$ and the same circumference. Its mesh meets $`\sigma d\to0`$, the fourth moment still gives a negligible chance of wrapping, and its worst risk is at most $`(2B+o(1))/\sigma`$.

### When the stationary rate dominates and the number of states is unrestricted

Suppose now $`\sigma/K\to\infty`$, with no upper restriction on $`\sigma`$. Set $`r=K^{-1/8}`$ and $`T=L+2r`$. Take $`n`$ a multiple of $`M`$ large enough that $`\sigma d\to0`$ and $`Md\to0`$, for instance $`n=M^2\lceil 1+\sigma B\rceil`$.

For (2) send the group containing the initial state, in a partition of the cycle into $`M`$ groups of consecutive equal numbers of mesh points. Use the arithmetic midpoint of the first and last point of that group. The initial position error is centered with variance $`(T^2/M^2-d^2)/12`$, independent of the cycle increments. Its absolute value is at most $`T/(2M)`$.

For (1) send the initial position plus independent normal noise of variance
```math
 w=(1+1/K)\,T^2/(2\pi e M^2)
```
reduced modulo $`T`$. This satisfies the information constraint for large $`K`$. The output entropy is at most $`\log T`$. Wrapping the noise into $`[-T/2,T/2)`$ reduces its differential entropy by at most the entropy of the integer winding number $`J_0`$. The normal tail gives $`\mathbb E|J_0|\le C e^{-c M^2}`$. Comparing its law to weights proportional to $`e^{-K|j|}`$ shows
```math
 H(J_0)\le K \mathbb E |J_0|+\log\sum_{j\in\mathbb Z} e^{-K|j|}=o(1/K).
```
Thus the mutual information is at most $`\log T-\tfrac12\log(2\pi e w)+o(1/K)\le K`$.

Subtract the indicated initial position estimate from the final position, reducing the result to $`[a-r,B+r)`$ and clipping to $`[a,B]`$. Without wrapping, the two independent errors give the sum of their variances. The chance of a wrong wrap is bounded by $`C_B r^{-4}(\sigma^{-1}+M^{-2})^2=o(\sigma^{-1}+M^{-2})`$ by the fourth moments. The loss after clipping is bounded by $`L^2`$. As $`T\to L`$, this proves the matching upper bounds. $`\square`$

## 6. Context and limits

The entropy production bound on temporal Fisher information in [Nishiyama and Hasegawa](https://arxiv.org/pdf/2504.04790#page=5), the current perturbation and pseudo entropy production in [Shiraishi](https://arxiv.org/pdf/2106.11634#page=6), and biased cycles as [Brownian clocks](https://journals.aps.org/prx/abstract/10.1103/PhysRevX.6.041053) are prior work. The [unified thermodynamic and kinetic inequality](https://arxiv.org/abs/2203.11501) also exploits the sum of traffic and the difference of currents. The Gaussian entropy and interval quantization bounds used here are classical. A comparison of these separate bounds would by itself give only their maximum.

The central additional steps here are the residual response estimate (8), the experiment with a random start in a common path, and the use of a bin recoverable at negligible cost to attain a lag near the upper endpoint while retaining the full coding interval. These give the sum even for dependent readings made by arbitrary finite-state stationary clocks. The first reading, second reading and total state count are distinct resources. In particular (1)–(2) use a perfectly observed final state with no independent size restriction.
