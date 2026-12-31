# The cost of a limited number of jumps

[Overview](README.md) · [The two reading budgets](DISSIPATION.md) · [State count without an activity cap](STATES.md)

## 1. A sharp law with three resources

Take a stationary finite continuous-time Markov chain with positive stationary masses $`\pi_i`$ and rates $`k_{ij}`$. Both the encoder and the chain can be designed for a fixed interval $`[a,B]`$, $`0<a<B`$, of unknown lags. The encoder at time zero uses the initial state and fresh randomness. At lag $`t`$ give the estimator this message $`S`$ and the **entire final state**. No jumps are observed. Minimize worst-case mean squared error over the interval. Put $`L=B-a`$ and $`K=\log M`$ with $`M`$ an integer tending to infinity.

In addition to a bound $`\sigma\ge0`$ on the stationary entropy production rate in nats per time, impose
```math
 A_*=\sum_i\pi_i\sum_{j\ne i} k_{ij}\le A.
```
This is the expected number of jumps per unit time. Let $`A\to\infty`$ at **any** rate. For $`x\in[0,\infty]`$ write $`u(x)\in[0,1]`$ for the unique solution, with endpoint values by continuity, of
```math
          2u\mathrm{atanh}u=x .
```
Define
```math
 J(A,h)=A\,u(h/A)^2,\qquad J=J(A,\sigma+K/B).
```

**Theorem.** With at most $`M`$ messages the optimal risk is asymptotic to
```math
                   \frac{B}{J}+\frac{L^2}{12M^2}.              \qquad\text{(1)}
```
With only $`I(S;X_0)\le K`$, replace $`12`$ by $`2\pi e`$. These equivalents apply to the whole sum and include $`\sigma=0`$ and the absence of an entropy production constraint. They still hold if every state's exit rate must be at most $`A`$, or if we additionally require a uniform stationary law. There is no independent bound on the size of the machine in this theorem.

When $`\sigma=0`$ and $`K\ll AB`$, the answer reduces to the information limit $`2B^2/K`$. For $`K\gg AB`$ the answer is the counting limit $`B/A`$. The formula joins these regimes even when the ratio of the forward and backward step probabilities in the optimal construction is **not an integer**. It is in general strictly larger in leading order than the maximum of the two separate bounds at a fixed positive ratio.

The activity counts transitions of the Markov state. Several parts of that state may change together. One of our constructions depends essentially on this convention. Construction and external readout lie outside this transition count.

## 2. Traffic and information

Set $`\psi(z)=2\sqrt z\mathrm{atanh}\sqrt z`$ for $`0\le z<1`$. Its series $`2\sum_{j\ge1} z^j/(2j-1)`$ gives strict increase and strict convexity. Thus $`u(x)^2`$ is increasing and concave, vanishes at zero and is asymptotic to $`x/2`$ there. In particular $`J(A,h)`$ is increasing in both arguments, homogeneous of degree one, and comparable to $`\min(A,h)`$ by absolute constants. Relative changes of $`o(1)`$ in the positive arguments therefore change $`J`$ by a relative $`o(1)`$ uniformly.

For the fluxes $`x=\pi_i k_{ij}, y=\pi_j k_{ji}`$ on an unordered edge and reading densities $`p_i(s)`$ as in [the response identities](DISSIPATION.md#2-a-lower-bound-at-any-rate), write
```math
 d=xp_i+yp_j,\qquad z=\frac{(xp_i-yp_j)^2}{d^2}.
```
Omit zero traffic. Then $`d\psi(z)`$ is the edge contribution to entropy production for the joint law of the initial message and current state. The integral of $`d`$ over edges and readings is $`A_*`$ at every $`s`$ by stationarity. Over $`[0,t]`$ the integral of $`d\psi(z)`$ is $`t\sigma_*+H(0)-H(t)`$, where $`\sigma_*`$ is the chain's stationary rate and $`H(s)=I(S;X_s)`$. Jensen's inequality with weights $`d`$ gives
```math
 \int_0^t \int \sum_{i\lt j} d\cdot z\,d\rho\,ds
 \le t J(A,\sigma+K/t),                                       \qquad\text{(2)}
```
where $`\rho`$ is the law of $`S`$. Equivalently the integrand is $`\sum (xp_i-yp_j)^2/(xp_i+yp_j)`$. For no entropy constraint use $`z\le1`$ directly.

For a clipped estimator $`g`$ let $`m(t)=\mathbb E_t g`$. Integrate the first [response identity (4)](DISSIPATION.md#2-a-lower-bound-at-any-rate) from $`s=0`$ to $`t`$ and apply Cauchy–Schwarz with weights $`d`$. The second identity bounds the other factor, giving
```math
 t^2 |m'(t)|^2\le t J(A,\sigma+K/t)\,\mathbb E\mathrm{Var}(g\mid S,X_0)
                 \le t J(A,\sigma+K/t) R .
```
Here $`R`$ is worst risk. Integrate on $`[B-J^{-1/4},B]`$ and bound the two biases by $`\sqrt R`$. Since $`J\to\infty`$, we obtain $`R\ge (1-o(1)) B/J`$ by considering only $`R=O(1/J)`$ for this lower bound.

To account for the coding term when it is relevant, take a subsequence where $`J/K\to\infty`$. Then $`\sigma/K\to\infty`$ and $`J_0=J(A,\sigma)\sim J`$. We may assume $`R=O(1/J+M^{-2})`$, so $`KR=o(1)`$. For the [stationary path score](DISSIPATION.md#3-how-much-estimation-error-is-in-the-path-fluctuations) use Jensen on the stationary edge fluxes alone. Its second moment on a length $`B`$ interval is
```math
 B\sum_{i\lt j}\frac{(x-y)^2}{x+y}\le B J_0.                    \qquad\text{(3)}
```
The residual estimate (8) there is unchanged. In the absence of a constraint, a one-way edge uses score coefficient $`1`$ along the occupied direction and contributes zero residual. The positive-time entropy loss calculation still applies within each closed component.

Use exactly the [experiment with a hidden first reading time](DISSIPATION.md#4-subtracting-a-fluctuation-while-the-start-time-is-hidden). In a bin with left end $`d_0`$ use
```math
       d_0+B-g(S,X_{d_0+B}) + Z_{d_0,B}/J_0
```
to estimate that time. Its mean squared error is at most $`R-(B-o(1))/J_0`$ by (3) and the correlation $`B+o(1)`$ from (10) there. The same coding bounds after supplying the bin prove the sum in (1) and its mutual information version. On any subsequence with $`J/K`$ bounded the coding term is negligible already. These cases suffice by subsequence extraction.

## 3. Selecting a rare coordinate at equilibrium

First take $`\sigma=0`$. Let
```math
 n=\min(AB,K^2),\quad A'=n/B,\quad m=\min(n,K),
 \qquad K'=(1-m^{-1/12})K,\qquad u=u(K'/n).
```
We can decrease $`u`$ by a relative $`o(1)`$ to make it rational. Use the resulting $`u`$ below, $`q=(1+u)/(1-u)`$ and $`D=n u^2`$. Then $`D\asymp m\to\infty`$, $`nu\log q\le K'`$ and
```math
 A'u^2\sim J(A,K/B).
```
For the last relation, if the rate cap was reduced, both expressions are asymptotic to $`K/(2B)`$.

Take the integer interval $`0,\ldots,N`$ with
```math
             N=\lceil nu+\sqrt n\,D^{1/3}\rceil .
```
One attempted step goes right or left with probabilities $`(1+u)/2,(1-u)/2`$, respectively. Stay put if a proposal would leave the interval. This transition $`P`$ is reversible with weights proportional to $`q^j`$. In particular the probability of the rare endpoint zero satisfies
```math
 p_0\ge \frac{q^{-N}}{N+1},\qquad
 N\log q\le K'\big(1+D^{-1/6}+1/(nu)\big).
```
Since $`nu\ge D`$ and $`\log(N+1)=O(\log K)`$, we have $`M p_0\ge\exp(c K m^{-1/12})`$ for all sufficiently large budgets.

Use $`M`$ coordinates with the product stationary law. At events of **one** Poisson process of rate $`A'`$, update **all** coordinates independently by $`P`$. The full generator is $`A'(P^{\otimes M}-I)`$. It is reversible and has exit rates at most $`A'`$. At the first reading send the index of the first coordinate at zero, using a default index if there is none. The probability of the latter case is at most $`\exp(-M p_0)=o(1/D)`$. Given success the selected coordinate evolves from zero with a fresh process of proposed steps, regardless of the other coordinates. The final estimator is its value divided by $`A'u`$, clipped to $`[a,B]`$.

Here is the error calculation. The unreflected walk $`Y_s`$ from zero has mean $`sA'u`$, variance $`sA'`$ and centered fourth moment $`3(sA')^2+sA'`$. Reflection only at zero adds
```math
 C_s=\max(0,-\inf_{v\le s}Y_v).
```
For an integer $`j>0`$ the chance of ever reaching $`-j`$ is at most $`q^{-j}`$ by the exponential martingale $`q^{-Y_s}`$. Hence $`\mathbb E C_B^k\le C_k u^{-k}`$ for $`k=2,4`$. The probability of reaching the upper wall by $`B`$ is at most
```math
 C\,\frac{n^2+n+u^{-4}}{n^2 D^{4/3}}=o(1/D),
```
by the fourth-moment maximal inequality for $`Y_s-sA'u`$ and the bound on $`C_B`$. The second moment of the lower reflection correction is $`o(n)`$. Thus, uniformly up to $`B`$, the unbounded-above reflected walk has squared error about its drift at most $`(1+o(1))n`$ in step units by the triangle inequality in $`L^2`$. After division by $`(A'u)^2`$, and charging at most $`L^2`$ on the two exceptional events, this proves the upper bound $`B/(A'u^2)(1+o(1))`$.

The choice of a rare coordinate breaks the symmetry of the **conditional** starting law. Only the index is retained. It can be crucial that the final state is available, since the decoder uses that index to choose what to inspect. The same $`M`$ values work for the information budget.

The product weights are rational. To get a uniform stationary law, split every state into a number of copies proportional to its mass. At each attempted update select the target copy uniformly within its group, even for a self proposal. Detailed balance gives a symmetric transition, the projected process is unchanged and the per-state rate bound is preserved.

## 4. Sharing activity with a directed cycle

A cycle operating at total rate $`A_c`$ and using stationary entropy production rate $`\sigma_c>0`$ has constant probabilities $`(1+v)/2,(1-v)/2`$ at a step with $`v=u(\sigma_c/A_c)`$. With no constraint take $`v=1`$. Use at least three sites with uniform weights. With mesh $`d=1/(A_c v)`$ in time units, the unwrapped displacement has mean $`t`$, variance $`t/J_c`$ and fourth centered moment
```math
             3(t/J_c)^2+d^2 t/J_c,\qquad J_c=A_c v^2 .
```
These follow from the two Poisson counts. Note $`d\le1/J_c`$ and the stationary entropy production is exactly $`A_c v\log((1+v)/(1-v))`$, infinite in the one-way case.

We give the design along subsequences where $`\sigma/K`$ tends to a limit in $`[0,\infty]`$. Existence of a further such subsequence inside any sequence proves the overall upper bound. If the limit is zero use only Section 3, since the relative change in the information argument of $`J`$ tends to zero. Suppose next that the limit is finite and positive. We may use $`A'=\min(A,K^2/B)`$ as before. Put
```math
 \lambda=K/(K+B\sigma),\qquad A_e=\lambda A',\qquad A_c=(1-\lambda)A'.
```
Use independent machines in continuous time, with a jump in one component at a time. The rate bound on the product is the sum of their bounds. On the cycle use $`\sigma_c=\sigma`$ and $`N_c=\lceil3B/d\rceil`$ sites, so its period is at least $`3B`$ and $`N_c=O_B(K^2)`$. Give its exact initial site. On the equilibrium machine use Section 3 with activity $`A_e`$ and $`\lfloor M/N_c\rfloor`$ messages. Together they fit in $`M`$ messages.

We have $`J_c\sim (1-\lambda)J`$ and $`J(A_e,\log(\lfloor M/N_c\rfloor)/B)\sim\lambda J`$, since the two designs have the same leading entropy per attempt. Recover the cycle displacement modulo its period in the interval starting at $`-B`$. A wrong wrap has probability $`O_B(J_c^{-2})=o(1/J)`$ by the fourth moment. Take weights $`\lambda`$ and $`1-\lambda`$ for the equilibrium estimate and the unwrapped cycle estimate and clip the combination. Before a possible wrap, independence and the zero mean of the cycle error give the upper bound
```math
 (1+o(1))\left(\lambda^2\frac{B}{\lambda J}
              +(1-\lambda)^2\frac{B}{(1-\lambda)J}\right)
       =(1+o(1))B/J
```
using the unconditional squared error of the ideal unwrapped combination. The contribution of a wrap is negligible.

Finally let $`\sigma/K\to\infty`$. Use only the cycle with $`A_c=A,\sigma_c=\sigma`$, so $`J_c\sim J`$ even when activity is very small relative to $`\sigma`$. Put
```math
 r=(J_c^{-1}+M^{-2})^{1/8},\qquad
 N_c=\lceil (L+2r)/d\rceil,\qquad T=N_c d .
```
Thus $`T\to L`$. Reduce the measured displacement to the interval of length $`T`$ starting at $`a-r`$, then clip.

For the message constraint use the closest of $`M`$ equally spaced representatives of the initial position on the circle. The signed rounding error has absolute value at most $`T/(2M)`$ and
```math
 \mathbb E\,(\text{rounding error})^2
           \le T^2/(12M^2)+O(Td/M).
```
Indeed squared circular distance to the closest representative has Lipschitz constant at most $`T/M`$, so the uniform mesh average differs from the integral average by at most $`Td/M=o(1/J_c)`$. This works also when there are fewer sites than messages. The initial error is independent of the motion error, which has mean zero. Under the information constraint alone use initial position plus wrapped normal noise of unwrapped variance $`(1+1/K)T^2/(2\pi e M^2)`$ as in [the circular encoding argument](DISSIPATION.md#when-the-stationary-rate-dominates-and-the-number-of-states-is-unrestricted). Its information cost is at most $`K`$.

For both codes a wrong wrap has probability bounded by
$`C_B r^{-4}(J_c^{-1}+M^{-2})^2=o(J_c^{-1}+M^{-2})`$ using the fourth moments. The risk is therefore bounded above by the claimed sum to relative $`o(1)`$. Products in this section preserve uniform weights if the equilibrium component was split into copies. This completes the proof. $`\square`$

## 5. What is known and what the construction does

The traffic inequality in (2) is the convexity argument behind the [unified thermodynamic–kinetic uncertainty relation of Vo, Vu and Hasegawa](https://arxiv.org/pdf/2203.11501#page=5). It bounds the same pseudo entropy production. The [temporal Fisher information bounds of Nishiyama and Hasegawa](https://arxiv.org/pdf/2504.04790#page=5) give limitations from entropy production and activity. In (2) one applies the traffic bound to the joint process with a remembered initial reading. At stationarity this costs the **lost information** in addition to steady entropy production. The score and scalar coding contributions use [the earlier two-reading argument](DISSIPATION.md).

[Gouëzel, Mathéus and Maucourant, Theorem 1.2 and Examples 2.1–2.2](https://arxiv.org/pdf/1209.3378#page=2) give a sharp lower bound on asymptotic entropy in terms of speed for symmetric walks on groups, with the same function $`2u\mathrm{atanh}u`$. A regular tree supplies equality at certain speeds. Our experiment with a chosen initial coordinate works for any limiting positive entropy per jump. It does not construct an integer-degree tree of arbitrary branching or settle equality for a fixed group.

The additional conclusions here are the uniform minimax equivalent with coding error, the reversible finite design reaching the curve for all ratios and the way of allocating the activity between that design and a steady current. A simultaneous change to a very long list costs one transition in our design. Counting changes of individual coordinates, bounding the total number of states, or asking for a separately limited second reading would require further arguments.
