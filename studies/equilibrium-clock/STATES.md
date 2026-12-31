# The number of internal states sets another limit on a clock

[Equilibrium bound](PROOF.md) · [Reading and dissipation budgets](DISSIPATION.md)

## 1. The complete asymptotic result for a finite state budget

Fix $`0<a<B`$, $`L=B-a`$. A finite time-homogeneous continuous-time Markov chain starts in stationarity, has at most $`M`$ states and is read in full at times 0 and $`t\in[a,B]`$. At a finite rate budget require the stationary entropy production rate in [the preceding result](DISSIPATION.md#1-three-budgets) to be at most $`\sigma`$. Permit $`\sigma=\infty`$ as well, with no reciprocity restriction then. Let $`R_M(\sigma)`$ be the infimum over all chains and estimators of the worst mean squared error. Then for **every sequence of rate budgets**
```math
 \boxed{\displaystyle R_M(\sigma)\sim
  \frac{BL}{M}\coth\left(\frac{L}{2M}
                   \left(\sigma+\frac{\log M}{B}\right)\right)}.       \qquad\text{(1)}
```
Use $`\coth(+\infty)=1`$. Requiring uniform stationary masses leaves the equivalent unchanged. This is a leading-order interpolation of two results.

When $`\sigma=o(M)`$ this is exactly the equivalent already proved in [equation (3)](DISSIPATION.md#1-three-budgets). Here we prove that if $`\sigma/M\to c\in(0,\infty]`$, then
```math
 \lim M R_M(\sigma)=BL\coth(cL/2).                            \qquad\text{(2)}
```
This covers the remaining sequences by taking subsequences. At unlimited rates the best possible order is $`1/M`$, even though limiting only the number of first messages permits order $`1/M^2`$. There is no upper bound on the jump rate of any individual state. A mechanism can revisit a state many times.

## 2. A path confined to an assigned set

Use any sequence of chains as in (2), with estimators $`g(X_0,X_t)`$ clipped to $`[a,B]`$ and worst risk $`R=O(1/M)`$. It suffices to prove a lower bound along such sequences. Drop states of zero stationary mass. Use a stationary version extended to earlier times as needed.

Fix $`0<h<L`$, independent of $`M`$. Consider any block of times $`[r,r+h]`$ with $`r\ge0`$. We assign the block a random set $`A`$ of states, determined **at its start** using only an earlier observation and an independent offset. Uniformly in $`r`$,
```math
 \Pr(X_s\in A\text{ throughout }[r,r+h])=1-o(1),\qquad
 \mathbb E|A|\le M\,\frac{h+o(1)}{L-h-o(1)} .                  \qquad\text{(3)}
```
The point of using an earlier observation is that the estimator of time used to define $`A`$ need not be the estimator used for the block's contribution to the variance.

To prove (3), put $`w=\eta=M^{-1/5}`$ and, for each pair of states, define
```math
 F(i,j)=\frac1w\int_a^{a+w}\left[(P_v g(i,\cdot))(j)-v\right]\,dv .
```
For a stationary path starting at a fixed time $`b`$, and any stopping time $`0\le T\le L-w`$ measured from $`b`$, we have
```math
 \mathbb E|F(X_b,X_{b+T})-T|^2
 \le \frac1w \mathbb E\int_a^{a+w}
       |g(X_b,X_{b+T+v})-(T+v)|^2\,dv
 \le LR/w.                                                    \qquad\text{(4)}
```
Use the strong Markov property for the first inequality and Jensen. For the second, on each path the translated integration interval is contained in $`[a,B]`$. Integrating the fixed-lag risk bound over that larger interval is legitimate. A bound at a prespecified lag by itself need not hold at a stopping time.

Choose $`Y`$ uniform in $`[0,L-h-w]`$, independently of the path. Given $`Y=y`$ put $`b=r-y`$ and
```math
 A=\{j:F(X_b,j)\in[y-\eta,y+h+\eta]\}.
```
By stationarity $`X_b`$ and $`Y`$ are independent, even though the time $`b`$ uses $`Y`$. Averaging over $`y`$ bounds the expected size by $`M(h+2\eta)/(L-h-w)`$. Apply (4) at the first exit from $`A`$ during the block, including starting outside and capping the time at $`y+h`$. An exit gives error at least $`\eta`$. This bounds the failure probability by $`LR/(w\eta^2)=o(1)`$ and proves (3).

## 3. The cost of keeping only the confined paths

In this section $`\sigma`$ is finite. Fix the offset $`y`$. Condition on information $`z`$ known at the block start, consisting of $`X_b,X_0`$ with $`b=r-y`$. Both are in the past or present. Denote by $`E`$ the event in (3) of remaining in the assigned set for the block. For each $`z`$ form the unnormalized expected directed crossing counts
```math
 n_{ij}(z)=\mathbb E[1_{\{z\}}1_E\,N_{ij}([r,r+h])\mid Y=y].
```
The symbol $`1_{\{z\}}`$ means the indicator for this value of the conditioning information. We require the bound
```math
 \sum_z\sum_{i\lt j}(n_{ij}(z)-n_{ji}(z))\log\frac{n_{ij}(z)}{n_{ji}(z)}
       \le h\sigma+\log M+3/e.                                \qquad\text{(5)}
```
This is where simply discarding the exceptional trajectories without examining their influence on the flux ratios would be risky.

Write $`\pi`$ for stationarity, $`a_{ij}=\pi_i k_{ij}`$ for the original stationary fluxes. For the full stationary block let
```math
 D_{\rm path}=\sum_{\text{jumps }i\to j}\log(a_{ij}/a_{ji}).
```
This is the log ratio of the path density to the reversed path density, by cancellation of holding terms and telescoping stationary weights. Hence $`\mathbb E D_{\rm path}=h\sigma_*\le h\sigma`$ and $`\mathbb E e^{-D_{\rm path}}=1`$. In particular
```math
 \mathbb E[1_E D_{\rm path}]\le h\sigma+1/e                   \qquad\text{(6)}
```
since $`x_-\le e^{-x}/e`$. No independence of the selection event is needed.

For fixed $`z`$ of positive retained probability, write $`v_i(s)`$ for the probability of surviving inside its assigned set from block time $`s`$ until $`h`$ when at $`i`$ in that set. It is positive there, nondecreasing in $`s`$ and equals one at $`h`$. Given $`z,E`$, the transition rates inside the set become
```math
 k^E_{ij}(s)=k_{ij}v_j(s)/v_i(s).
```
This follows by conditioning one infinitesimal transition, or by dividing the killed transition times the remaining survival probability by the present survival probability. The Markov property and the fact that $`z`$ is already known at the start are essential. Let $`q(s)`$ be the normalized conditional state distribution on these paths.

By the log-sum inequality the entropy expression on the left of (5) for this $`z`$, divided by $`\Pr(z,E\mid Y=y)`$, is bounded by the time integral of the corresponding instantaneous expression with fluxes $`q_i k^E_{ij}`$. Expand the directed log ratio as
```math
 \log\frac{q_i k^E_{ij}}{q_j k^E_{ji}}
  =\log\frac{a_{ij}}{a_{ji}}
   +\log\frac{q_i/\pi_i}{q_j/\pi_j}
   +2\log\frac{v_j}{v_i}.
```
The first term integrates to the conditional expectation of $`D_{\rm path}`$. The second integrates to $`D(q(0)\Vert\pi)-D(q(h)\Vert\pi)`$ by the forward equation. Components outside the support can be dropped and one can start the differentiation at a positive time and pass to zero by continuity of entropy. Inside any retained connected component all states are accessible in positive time. For the third term, on each retained path,
```math
 \sum_{\text{jumps }i\to j}\log(v_j(s)/v_i(s))
 =-\log v_{X_r}(0)-\int_0^h \partial_s \log v_{X_{r+s}}(s)\,ds
 \le -\log v_{X_r}(0).
```
Indeed the terminal log survival is zero and survival increases as the required duration decreases.

Multiply back by the retained weights and sum. The starting entropy terms cost at most $`\sum_i\pi_i\log(1/\pi_i)\le\log M`$ since the retained starting mass at $`i`$ is at most $`\pi_i`$. The last term costs at most $`2/e`$, since conditional on $`z,X_r=i`$ the chance of retention is $`v_i(0)`$, and $`-x\log x\le1/e`$. With (6) this proves (5). The bound holds before averaging over the offset.

## 4. Removing circulations without losing the signal

For a remaining wait $`s\ge0`$ let $`f_s(i,j)=(P_s g(i,\cdot))(j)`$. Take $`0\le s\le B-h`$ and use the block with $`r=B-h-s`$. Freeze $`s`$ throughout this block and let the first argument of $`f_s`$ be $`X_0`$. Define
```math
 \begin{aligned}
 C_s&=\mathbb E\sum_{\text{block jumps }i\to j}
               (f_s(X_0,j)-f_s(X_0,i))^2,
 \\ J_s&=\mathbb E[1_E(f_s(X_0,X_{r+h})-f_s(X_0,X_r))].
 \end{aligned}
```
Include the independent offset in the expectation. Since the two endpoints with the extra wait $`s`$ correspond to lags $`B`$ and $`B-h`$, the unrestricted mean difference is $`h+O(\sqrt R)`$. Boundedness of the estimates and (3) give $`J_s=h+o(1)`$ uniformly in $`s`$.

Work first with the counts at fixed $`y,z`$. Orient each edge in the direction of its positive net count $`m=|n_{ij}-n_{ji}|`$, dropping ties. Write $`d=n_{ij}+n_{ji}`$ for its total count. The oriented net flow has divergence equal to the retained initial mass minus the retained final mass, by telescoping paths. Subtract directed cycles until the remaining flow $`\ell`$ is acyclic, keeping $`0\le\ell\le m`$. This preserves its integral against every potential difference. The total remaining length $`\sum\ell`$ is at most $`|A|\Pr(z,E\mid Y=y)`$. Indeed the total positive divergence is at most this probability, and an acyclic flow is a sum of source-to-sink paths with at most $`|A|-1`$ edges each, by successive path subtraction.

In the next displays sum over all these edges and $`z`$ and integrate over $`y`$ with its uniform law. Let $`H_*=\sum\ell`$, so $`H_*\le\mathbb E|A|`$. Since $`z`$ includes $`X_0`$, $`f_s(X_0,\cdot)`$ is a fixed potential in each calculation. Therefore
```math
 J_s^2=\left(\sum\ell\,\Delta f_s\right)^2
 \le C_s\sum \ell^2/d\le C_s\sum\ell\,m/d.                    \qquad\text{(7)}
```
The squared jump cost on retained paths is at most the unrestricted cost $`C_s`$. If the rate budget is infinite simply use $`m/d\le1`$. Otherwise $`m/d=\tanh(|\log(n_{ij}/n_{ji})|/2)`$. Jensen for the concave increasing hyperbolic tangent, together with $`\ell\le m`$ and (5), gives
```math
 \sum\ell\,m/d\le H_*\tanh\frac{h\sigma+\log M+3/e}{2H_*}.      \qquad\text{(8)}
```
The right side is increasing in $`H_*`$, by concavity and the value zero at the origin of the hyperbolic tangent. Use (3) to replace $`H_*`$ by $`M(h+o(1))/(L-h-o(1))`$. For large $`M`$, $`J_s>0`$ so a zero total length does not arise.

It follows uniformly in $`s`$ for fixed $`h`$ that along $`\sigma/M\to c\in(0,\infty]`$,
```math
 \liminf_{M\to\infty} M C_s
       \ge h(L-h)\coth(c(L-h)/2).                            \qquad\text{(9)}
```
The case $`c=\infty`$ uses just (7), including for one-way edges.

## 5. Why the upper endpoint of the time interval enters

At each candidate lag $`t`$ the process $`f_{t-u}(X_0,X_u)`$ for $`0\le u\le t`$ is the martingale giving the conditional estimate with the remaining wait integrated out. Its expected sum of squared jumps is $`\mathbb E\mathrm{Var}(g(X_0,X_t)\mid X_0)\le R`$. This also follows directly by differentiating its second moment as in [equation (4)](DISSIPATION.md#2-a-lower-bound-at-any-rate). Integrate in $`t`$ over $`[B-h,B]`$ and change variables to the remaining wait $`s=t-u`$. For each $`0\le s\le B-h`$, all jump times $`u\in[B-h-s,B-s]`$ contribute. These give exactly the fixed-potential cost in section 4. The rest is nonnegative. Thus
```math
 h R\ge \int_0^{B-h} C_s\,ds .
```
This change of variables can be done inside the finite path sums with the integration in $`t`$, or on the integrated jump intensities. Inserting (9) and then taking $`h\downarrow0`$ proves the lower bound in (2). This step is needed even when $`B/L`$ is not an integer.

## 6. The matching circle

Take the [biased cycle](DISSIPATION.md#5-a-reversible-clock-and-a-rotating-clock) with $`M`$ states and circumference $`T=L+2M^{-1/8}`$. With mesh $`d=T/M`$ use forward and backward rates giving net speed one and log ratio $`\sigma d`$ for finite budget. At infinite budget take just forward jumps at rate $`1/d`$. From the exact two states unwrap the displacement into $`[a-M^{-1/8},B+M^{-1/8})`$ and clip it to $`[a,B]`$.

For $`\sigma/M\to c>0`$ including $`c=\infty`$, the centered unwrapped variance at lag $`t`$ is $`t d\coth(\sigma d/2)`$ and its fourth moment is $`O_B(M^{-2})`$, with the same formulas by the one-way limit. Thus the chance that the noise exceeds the margin is $`O_B(M^{-3/2})`$. The bounded loss on this event is negligible. Taking the largest allowed $`t`$ gives the upper bound $`BL\coth(cL/2)`$ after multiplication by $`M`$. This proves (2) and hence (1). $`\square`$

## 7. Related limits and distinctions

- [Aldous and Shepp](https://doi.org/10.1080/15326348708807067) identify the least variable absorption time at a fixed phase count. [Woods and coauthors](https://arxiv.org/abs/1806.00491) study the dimension dependence of clocks producing ticks. A first arrival or an announced tick is different data from two states at an unknown separation.
- [Pietzonka, Barato and Seifert](https://arxiv.org/abs/1605.07542) obtain affinity and topology bounds on current fluctuations, with a biased ring central to the comparison. The hyperbolic function of an affinity per edge and attainment by a uniform ring have clear precedents. The quantity here is a minimax error over all endpoint estimators, including biased ones, for a prescribed interval of possible lags.
- [Prech and coauthors](https://arxiv.org/abs/2406.19450) consider a sustained record of jumps. In our experiment the number of turns around a cycle is not observed. This is why the interval length $`B-a`$ is important even for the best cyclic mechanism.

The additional ingredients here are the stopping-time assignment of a small set of states, the entropy estimate on the trajectories that stay in the set, and the integration over remaining waits to convert the state count into an endpoint estimation bound. The statement concerns ordinary continuous-time chains, stationary starts and a fixed positive interval of positive length. Rates and the chain may be chosen anew for each budget.
