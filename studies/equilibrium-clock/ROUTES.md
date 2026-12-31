# At the jump limit, time counts lost information and routes must merge

[Joint problem](JOINT.md) · [Binary games](GAME.md)

## 1. What a typical path must do

Use the finite machines and optimality assumption of [the local game theorem](GAME.md#1-a-finite-list-for-every-destination-bound). In particular $`K=\log M`$, $`\sigma=o(K)`$, $`K/(AB)\to c\in(0,\infty)`$ and the worst squared risk is asymptotic to $`B/(A u^2)`$, where
```math
 p=1/(q+1),\qquad u=1-2p,\qquad c=u\log q,\qquad q>1 .
```
Start in stationarity. Denote the count of actual transitions by $`N_t`$ and let $`\nu_{i,t}(s)=\Pr(X_0=s\mid X_t=i)`$ at deterministic time $`t`$. Use these **same deterministic-time functions** if evaluating at a random time.

**Information along a path.** Regardless of integrality,
```math
 \mathbb E\sup_{0\le t\le B}\left|
       -\log\nu_{X_t,t}(X_0)-c N_t\right|=o(K),\qquad
                    \mathbb E|cN_B-K|=o(K).                    \qquad\text{(1)}
```

**Routes.** Suppose $`q`$ is not an integer. Fix $`0<\beta<1`$, set $`m=\lfloor\beta K/c\rfloor`$, and stop just before jump $`m+1`$. With probability tending to one this occurs before $`B`$. Write $`Y_0,\ldots,Y_m`$ for the visited vertices including the start. Delete any step immediately followed by its reverse, repeating until no such pair remains. Call the resulting route $`W_m`$ and its length $`D_m`$. There are constants $`\eta,\gamma>0`$ such that
```math
                   \Pr\{D_m\ge(u+\eta)m\}\longrightarrow1.     \qquad\text{(2)}
```
Moreover, even with $`X_0,Y_m`$ and the **exact time of jump $`m+1`$** given, any list of at most $`\exp(\gamma m)`$ candidate reduced routes contains $`W_m`$ with probability tending to zero. Use arbitrary defaults if the cut does not occur by $`B`$. Equivalently for the counting consequence, with high probability these endpoints allow more than $`\exp(\gamma m)`$ distinct nonbacktracking routes of length at most $`m`$.

Thus a locally tree-like device up to a fixed positive fraction of its number of jumps cannot attain the bound. For example the shortest cycle length divided by $`K`$ must tend to zero. This does not rule out graphs with many early mergers. The assertion is about state trajectories, not parallel names assigned to one transition between two states.

## 2. An information identity uniform over the path

For a jump $`i\to j`$ put $`R=k^*_{ij}\nu_{j,t}(X_0)/(k_{ij}\nu_{i,t}(X_0))`$, $`\ell=-\log R`$, and $`S=1-2\mathbf1_{\{R\ge1\}}`$. The intensity measure here includes time in $`[0,B]`$, the actual directed jump, and the initial state. Its mass is $`BA_*\sim BA`$. Under its normalization
```math
                     \mathbb E|\ell-S\log q|\to0.
```
Indeed [the necessary condition](JOINT.md#5-why-an-average-of-different-ratios-is-problematic) gives convergence in probability and $`L^1`$ convergence of $`|\ell|\tanh(|\ell|/2)`$ to $`c`$. This controls the tails of $`|\ell|`$.

The integral of $`|\partial_t\log\nu_{X_t,t}(X_0)|`$ along the path has expectation at most $`2\sqrt{BA_*}`$ by [the time score estimate (3)](GAME.md#2-making-a-finite-time-game). The stationary part of the log ratio has negligible total absolute contribution. Under normalized traffic its absolute mean is at most
```math
          \sigma_*/A_*+2\sqrt{2\sigma_*/A_*}=o(1).
```
For this, the signed mean of $`\log(k_{ij}/k^*_{ij})`$ is $`\sigma_*/A_*`$. On the negative part use $`x\log(y/x)\le y-x`$ and Pinsker for the directed flow and its reverse.

The jump of $`-\log\nu_{X_t,t}(X_0)`$ is $`\ell-\log(k_{ij}/k^*_{ij})`$. At zero the initial surprisal is zero. Integrate between jumps and add them, giving uniform-in-time $`L^1`$ error $`o(K)`$ in replacing the process by $`\log q\sum S`$. Every chain here is finite. On a realized path the only initial interval starts at the initial state, where the diagonal transition probability tends to one.

The compensated sum of $`S-u`$ is a martingale with expected quadratic variation at most $`4BA_*`$. Its expected supremum in absolute value is $`O(\sqrt K)`$ by the $`L^2`$ maximal inequality. Its compensator has expected total variation $`o(K)`$ by the column error in [the finite-time game](GAME.md#2-making-a-finite-time-game), since the conditional mean sign given the time, state and initial label is one minus twice the column payoff. This proves the first assertion of (1). It includes left limits with the same deterministic-time kernels.

The final surprisal $`Z=-\log\nu_{X_B,B}(X_0)`$ has mean $`K-o(K)`$ by the saturation of the initial and final information in [the joint proof](JOINT.md#5-why-an-average-of-different-ratios-is-problematic). Also $`\Pr(Z>K+x)\le e^{-x}`$ for $`x>0`$ since there are at most $`M`$ possible initial states. Thus $`\mathbb E|Z-K|=o(K)`$, proving the second assertion of (1).

## 3. What most jump states look like

Use the embedded transitions $`P_{ij}=k_{ij}/r_i`$, $`\widehat P_{ij}=k^*_{ij}/r_i`$ off the diagonal, and the probability $`\mu_i=\pi_i r_i/A_*`$. States of zero rate can be discarded for the embedded transitions. These transitions are time reverses in $`\mu`$. In (1) the event of no jump by $`B`$ has probability tending to zero, so ignoring initial zero-rate states has negligible cost.

For any fixed $`\zeta>0`$, outside states of $`\mu`$-probability $`o(1)`$,
```math
 \max_j P_{ij}\le p+\zeta,\qquad
 \max_j\widehat P_{ij}\le p+\zeta,\qquad
                   \sum_j|P_{ij}-\widehat P_{ij}|\le\zeta.       \qquad\text{(3)}
```
The last assertion follows from Pinsker as above. For the first, a row of the local game with weight $`\ge p+\zeta`$ either has payoff below $`p/2`$, costing at least $`(p+\zeta)p/2`$ in the first weighted error, or has payoff $`\ge p/2`$, costing at least $`\zeta p/2`$ in the column error on columns with entry one there. The expected sum of these errors tends to zero. Use smaller tolerances to get the second bound too.

Call the states satisfying (3) good. The expected number of jumps from bad states up to $`B`$ is $`BA_*\mu(\text{bad})=o(K)`$. In particular the first $`m+1`$ departing states have $`o(m)`$ bad visits in probability, by (1). In the rest of the proof a small positive $`\zeta`$ is fixed before taking the limit.

Choose $`\epsilon,\alpha>0`$ depending only on $`p`$ so that at each good vertex the set
```math
                           \{j:P_{ij}\le p-\epsilon\}
```
has total $`\widehat P`$ probability at least $`\alpha`$, for all sufficiently small $`\zeta`$. Indeed choose $`\epsilon`$ with $`\lfloor1/(p-\epsilon)\rfloor=\lfloor1/p\rfloor`$. At most that many terms can exceed $`p-\epsilon`$, and their total under $`\widehat P`$ is at most $`(p+\zeta)\lfloor1/p\rfloor<1`$ by nonintegrality. Call the displayed choices light.

## 4. Many light choices survive in reverse

The reduction in Section 1 is ordinary lifting to the tree of reduced routes. At positive distance from a specified lift there is **one** neighbor decreasing distance. There is none at zero. Adjacent vertices in our graph are distinct states, with a single transition probability after any parallel rates are added.

Look at the reversed sequence $`Y_m,\ldots,Y_0`$. We show that with high probability at a fixed positive fraction of its positions $`j<m`$, its next choice is light and the reversed lifted walk does not return to that lift before the end. This means that in the **forward** direction, at the corresponding vertex the first edge back along the reduced route to $`Y_0`$ is a light choice.

First work under the stationary embedded reversed walk $`\widehat P`$. We establish the assertion with exponentially small failure **apart from paths with many bad visits**. The estimates are uniform for $`\zeta`$ below a fixed $`\zeta_0>0`$ with $`p_0=p+\zeta_0<1/2`$. Put $`q_0=(1-p_0)/p_0>1`$. At a good vertex $`q_0^{-\mathrm{distance}}`$ is a supermartingale up to hitting a target lift or a bad vertex, since the chance of moving closer is at most $`p_0`$.

Fix a large integer $`H`$. At each position with room for $`H`$ further steps count a success if the current state is bad or if the first choice is light and, within those $`H`$ steps, either a bad state is visited or there is no return to the initial lift. Conditional on the past the success probability is at least $`\delta=\alpha(1-1/q_0)>0`$, by stopping the supermartingale after the first step. Group positions by their index modulo $`H`$. The windows in each group do not overlap in their steps. The martingale bounded-differences inequality in each group shows that at least $`\delta m/2`$ successes occur except with probability $`O_H(e^{-c_H m})`$. At most $`(H+1)`$ windows per bad visit can owe their success to it.

We also need to exclude many long returns. Fix $`\theta=\frac12\log q_0`$. The expected one-step factor in $`e^{-\theta\,\mathrm{distance}}`$ relative to a fixed target lift at a good state is at most
```math
              \rho=p_0 e^\theta+(1-p_0)e^{-\theta}<1.
```
At a bad state use $`e^\theta`$. Thus in any specified interval of $`l`$ steps, conditional on its beginning, the probability of return to its initial lift with at most $`\kappa l`$ bad departures is at most
$`\rho^{(1-\kappa)l} e^{\theta\kappa l}\le e^{-c_1 l}`$
for small fixed $`\kappa>0`$. Divide the distance exponential by the product of these upper factors to obtain the nonnegative supermartingale proving this bound.

If at least $`\delta m/8`$ starting positions have some return at distance in time at least $`H`$, choose the earliest such start, take one such interval and continue at its end, excluding the end itself from the preceding half-open interval. The disjoint intervals so chosen have total length at least $`\delta m/8`$, since their union covers all those starts. With at most $`\xi m`$ bad visits, at most $`\xi m/\kappa`$ of this length is in intervals violating the bad fraction. For sufficiently small $`\xi`$ there remain disjoint intervals of total length at least $`\delta m/16`$, each of length at least $`H`$ and each satisfying the return bound. For any fixed set of disjoint intervals multiply the conditional bounds. The number of possible collections is at most $`\exp(O(m\log H/H)+o(m))`$, by choosing up to $`m/H`$ starts and as many ends from $`m+1`$ positions. Choose $`H`$ so large that the union bound is exponentially small. Now further decrease $`\xi`$ to make $`(H+1)\xi<\delta/8`$. At least $`\delta m/4`$ of the light steps survive to the end, outside the stated exceptions.

To transfer this estimate, start a forward embedded chain with its actual initial law $`\pi`$. On paths started at positive rate its density relative to the forward embedded stationary law is $`A_*/r_{Y_0}`$, and reversal of the latter law gives exactly the reversed walk used above. States of initial rate less than one have probability $`o(1)`$ since otherwise the probability of no jump before $`B`$ would be at least $`e^{-B}`$ times that probability. On the rest the density is at most $`A_*=O(K)`$. Thus the exponentially small exceptional probability remains negligible, and many bad visits have already been excluded in Section 3. This argument requires no stationarity assumption at the random observation time.

## 5. Extra distance, then a list-size bound

In forward order the conditional drift of the reduced length is one minus twice the probability of choosing the edge back along the current reduced word, or one at zero. At good states it is at least $`u-2\zeta`$ and at good states with a light backward choice it is at least $`u+2\epsilon`$. At bad states use $`-1`$. The count proved in Section 4 loses at most one position at the terminal endpoint. The martingale fluctuations for these bounded increments are $`o(m)`$ in probability. This proves (2) for some $`\eta>0`$ independent of sufficiently small $`\zeta`$.

Use $`\zeta`$ small enough, then a small fixed $`\xi'>0`$, so that
```math
             (u+\eta-\xi')\log\frac{1-p-\zeta}{p+\zeta}>c+3\gamma    \qquad\text{(5)}
```
for some $`\gamma>0`$. Take any specific reduced route of length $`D`$ starting at $`i`$ in reverse order, and lift its other endpoint to the tree of routes starting there at $`i`$. The reversed embedded walk from $`i`$ reaches that lift in $`m`$ steps with at most $`\xi' m`$ bad departures with probability at most
```math
                         \left(\frac{1-p-\zeta}{p+\zeta}\right)^{-D+\xi'm}.
```
Indeed use the supermartingale for this base with the additional factor of its reciprocal per bad departure, at which the distance might decrease by one for certain. This also works without stopping at the target.

To apply this bound without revealing information through the random time, consider the actual stationary jumps at time $`t\in[0,B]`$. Their pre-jump state $`i`$ has intensity $`\pi_i r_i\,dt`$. Given this time and state in that intensity measure, the past of length $`t`$ is the reversed continuous-time chain from $`i`$. This follows because the jump hazard depends only on $`i`$. The event that the jump is number $`m+1`$ requires exactly $`m`$ past jumps. The probability of any specified reduced past route and this count is at most the bound for its first $`m`$ embedded steps, dropping the timing restriction.

By (1) and the left limit at this jump, with probability tending to one the actual initial state is among the at most $`\exp((c+\gamma/2)m)`$ candidates $`s`$ with
```math
                       \nu_{i,t}(s)\ge e^{-(c+\gamma/2)m}.
```
For each candidate the list has at most $`\exp(\gamma m)`$ possible reduced routes. Restrict to lengths at least $`(u+\eta)m`$ by (2) and to at most $`\xi' m`$ bad visits by Section 3. The union bound and (5), integrated against the jump intensity, give probability at most
```math
                      BA_* \exp(-3\gamma m/2)=o(1)
```
on these events. The remaining exceptional events have probability tending to zero. This proves the list assertion, allowing any deterministic list depending on both endpoints and time, and also randomized lists by conditioning on independent randomness. $`\square`$

The integer case admits the tree construction in [Section 3 of the joint proof](JOINT.md#3-the-equilibrium-resource-at-the-two-ends). For the noninteger case these necessary mergers apply even to devices of growing degree with highly nonuniform rates. We have no matching design or universal impossibility from this argument alone.
