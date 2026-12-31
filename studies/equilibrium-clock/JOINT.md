# Both the size and the activity of the machine are limited

[State count](STATES.md) · [Activity](ACTIVITY.md) · [Local games](GAME.md) · [Necessary route mergers](ROUTES.md)

## 1. Two necessary bounds

Use the state experiment, with $`M`$ states at most, $`K=\log M`$, interval $`[a,B]`$, $`L=B-a`$, stationary jump rate at most $`A`$ and stationary entropy production rate at most $`\sigma`$. Both $`M`$ and $`A`$ go to infinity. Write
```math
 h=\sigma+K/B,\quad 2u(x)\mathrm{atanh}u(x)=x,\quad
 J(A,h)=A u(h/A)^2 .
```
In particular $`u(+\infty)=1`$. If $`R`$ is the minimax squared error, the two results give
```math
 R\ \ge\ (1-o(1))B\max\left\{
       \frac{L}{M}\coth\left(\frac{Lh}{2M}\right),
       \frac{1}{J(A,h)}
       \right\}.                                             \qquad\text{(1)}
```
Each chain with at most $`M`$ states has initial information at most $`K`$ nats. No further message constraint is imposed here.

We prove matching upper bounds under any of the following conditions. They hold with uniform stationary weights and a **per-state** rate bound $`A`$.

- $`\sigma/K\to\infty`$.
- $`h/A\to0`$ or $`h/A\to\infty`$.
- $`h/A\to c\in(0,\infty)`$ with $`(1+u(c))/(1-u(c))`$ an integer.

We also give a necessary local condition for any remaining case.

## 2. Choosing the period and the mesh

Suppose $`\sigma/K\to\infty`$. In (1) one can replace $`h`$ by $`\sigma`$ to relative $`o(1)`$ by concavity of $`\tanh`$ and of $`u^2`$. Put
```math
 v=u(\sigma/A),\quad r_0=Av,\qquad r=\min(r_0,M/L).
```
A cycle with net forward rate $`s>0`$ costs total rate $`s\coth(\sigma/(2s))`$ if the entropy constraint is tight. This rate is strictly increasing with $`s`$, and at $`r_0`$ it is $`A`$. For infinite $`\sigma`$ use a one-way cycle. The reciprocal of the time variance per unit time is $`s\tanh(\sigma/(2s))`$, increasing by concavity. Thus at $`s=r`$ this reciprocal is exactly the smaller of the two reciprocals in braces in (1) with $`h`$ replaced by $`\sigma`$.

Take $`D=r\tanh(\sigma/(2r))`$ and $`s=r/(1+D^{-1/8})`$. Use all $`M`$ sites with time mesh $`1/s`$. The period is at least $`L+L D^{-1/8}`$. We have $`D\to\infty`$ and $`J_s=s\tanh(\sigma/(2s))\sim D`$. Use the displacement representative starting at $`a-L D^{-1/8}/2`$. The centered unwrapped fourth moment is bounded by $`C_B(D^{-2}+s^{-2}/D)=O_B(D^{-2})`$ by the [cycle calculation](ACTIVITY.md#4-sharing-activity-with-a-directed-cycle). The probability of a wrong wrap is $`O_B(D^{-3/2})`$. Clipping and using the unwrapped variance bound $`B/J_s`$ proves equality in (1) to leading order.

## 3. The equilibrium resource at the two ends

It remains to consider $`\sigma=O(K)`$ by subsequences, so $`h=O(K)`$ and the larger bound in (1) is the activity bound to leading order. First consider a **reversible** design using $`M`$ states, with $`x=K/(AB)`$.

If $`x\to0`$, the [triangle construction](PROOF.md#4-folding-onto-finitely-many-triangle-labels) can run within the cap. In its notation $`D\sim K`$, choose
```math
 \epsilon=\max(D^{-1},(K/A)^{1/4}),\qquad
 v=(D-4D^{2/3})/B .
```
Then the attempt rate $`v/\mu=O_B(K/\epsilon^2)=o(A)`$, still $`O_B(D^3)`$. The disk increment estimates need only $`\epsilon\to0`$. The bound on word length holds for $`\epsilon\le1`$, and the error from the equal-area cells can only decrease in the bound $`C\eta/\epsilon`$ for the larger radius. All other estimates there are unchanged. This gives $`2B^2/K\sim B/J(A,K/B)`$.

If $`x\to\infty`$, take an integer $`q\ge2`$ tending slowly to infinity with $`\log q=o(x)`$, for instance $`q=\lfloor\exp(\sqrt x)\rfloor`$. If $`x\to c`$ in the last case of Section 1 use its fixed integer $`q`$. Put $`v=(q-1)/(q+1)`$ and
```math
            n=\min\left(AB,\frac{K-K^{3/4}}{v\log q}\right).
```
Use $`q+1`$ independent uniform perfect matchings on the largest even number of labels not exceeding $`M`$. At Poisson rate $`n/B`$, choose a uniform one and cross it. The resulting chain is symmetric and uniform. The free reduction of the sequence of matching indices cancels consecutive repeated indices. Its length process from zero has probabilities $`(1+v)/2,(1-v)/2`$ of going up and down at positive length, and always goes up at zero.

For a direct comparison with the free walk of drift $`v`$ per attempt, use the same signs and replace a down proposal at zero by an up step. The length equals the free walk plus the smallest nonnegative **even** number at least its running negative minimum (or zero when the minimum is positive). This follows by induction over proposals. Its correction has bounded fourth moment uniformly for $`q\ge2`$, by the hitting estimate in [the rare coordinate calculation](ACTIVITY.md#3-selecting-a-rare-coordinate-at-equilibrium). Thus at any lag up to $`B`$ the squared error of the length around $`nvt/B`$ has mean at most $`(1+o(1))n`$. Here $`n\to\infty`$, $`n=O(K)`$, and $`nv^2\sim B J(A,K/B)`$ in both regimes.

Recover the reduced word of length at most
```math
               m=\left\lfloor(K-K^{3/4}/2)/\log q\right\rfloor
```
from the endpoints when unique. There are at most $`C q^m`$ such words. The [matching collision estimate](PROOF.md#why-a-fixed-choice-of-matchings-works-at-every-lag) applies unchanged, including when $`q`$ grows, since along a fixed word only the exposed partners for the next matching matter. Union bound over the first $`\lceil K^2\rceil`$ jump numbers of the true path and over possible competing words. There is one choice of matchings with collision probability $`O(K^4\exp(-K^{3/4}/2))`$ up to those jump numbers whenever the true word has length at most $`m`$. Longer Poisson counts through $`B`$ have probability $`o(1/K)`$.

For fixed $`q`$, the gap $`m-nv`$ is at least $`c_q K^{3/4}`$ eventually. The chance of exceeding it at any prescribed lag is at most $`C\exp(-c_q\sqrt K)`$ by the bounded-step Poisson exponential moment estimate and the geometric tail for the reflection correction. When $`q`$ grows, $`m/n\to\infty`$ since $`\log q=o(x)`$ and $`n\le K/x`$. The Poisson count bound alone gives failure probability $`o(1/n)`$. Divide the recovered length by $`nv/B`$ and clip, with an arbitrary default in the allowed interval. We obtain worst risk at most $`(1+o(1)) B^2/(nv^2)`$ as claimed.

## 4. Combining the two machines

Suppose along a subsequence $`\sigma/K\to c_0<\infty`$. If $`c_0=0`$, use Section 3 alone. For $`c_0>0`$, cap the activity first at $`A'=\min(A,K^2/B)`$. This changes $`J(A,h)`$ by relative $`o(1)`$, as in [the two-machine construction](ACTIVITY.md#4-sharing-activity-with-a-directed-cycle). Use $`\lambda=K/(K+B\sigma)`$ of $`A'`$ on the equilibrium machine, the rest on a cycle of period at least $`3B`$ and rate of entropy production $`\sigma`$. As there, the cycle needs $`N_c=O_B(K^2)`$ sites. Use at most $`\lfloor M/N_c\rfloor`$ states for the equilibrium factor, so its logarithmic budget is $`K-O(\log K)`$. Its entropy per attempt has the same limit as $`h/A`$. Section 3 therefore supplies the stated construction. The clipped combination of estimates with weights $`\lambda,1-\lambda`$ has variance contribution at most $`(1+o(1)) B/J(A,h)`$ including the squared bias and rare wrong wraps, by the same independence calculation. The total state count and the maximum exit rate satisfy both limits.

This proves the asserted cases. Integer branching enters only in Section 3, where the $`q`$ choices that extend a word and the one that shortens it determine the step law. Sharp entropy versus drift for regular trees has the precedent discussed in [the comparison with group walks](ACTIVITY.md#5-what-is-known-and-what-the-construction-does).

## 5. Why an average of different ratios is problematic

Suppose $`\sigma=O(K)`$, $`h/A\to c\in(0,\infty)`$ and the risk of a sequence is asymptotic to $`B/(Au(c)^2)`$. Sample a stationary path. In the intensity measure of actual directed jumps during $`[0,B]`$, include the starting state $`S=X_0`$ and the time $`s`$. On a jump $`i\to j`$ define
```math
 \ell=\log\frac{a_{ij}p_i(s)}{a_{ji}p_j(s)},\qquad
 a_{ij}=\pi_i k_{ij},\quad p_i(s)=\Pr(X_s=i\mid S)/\pi_i .
```
The expected jump count is asymptotic to $`BA`$. Normalizing the intensity measure to a probability, we have
```math
 |\ell|\longrightarrow 2\mathrm{atanh}u(c)
                       \quad\text{in probability}.           \qquad\text{(2)}
```
The probability of the positive sign tends to $`(1+u(c))/2`$. These statements concern a typical jump in the above expected-count measure. They allow exceptional jumps. In equilibrium the stationary factors in $`\ell`$ cancel.

To prove this, the bias bound on $`[B-K^{-1/4},B]`$ supplies $`t`$ in it with $`m'(t)\ge1-o(1)`$. The integrated response proof in [Section 2](ACTIVITY.md#2-traffic-and-information) forces the integral of $`d\cdot z`$ there over $`[0,t]`$ to be at least $`(1-o(1))t A u(c)^2`$. Over $`[0,B]`$ the corresponding upper bound is $`BA u(h/A)^2`$. Thus after normalization by $`BA`$, this integral tends to $`u(c)^2`$. Include missing mass $`1-A_*/A`$ with $`z=0`$ so this is the expectation of $`z`$ under a probability. The expectation of $`\psi(z)`$ is at most $`h/A\to c=\psi(u(c)^2)`$. Subtract the tangent to $`\psi`$ at $`u(c)^2`$. The remainder is strictly positive away from that point and has expectation tending to zero. Hence $`z\to u(c)^2`$ in probability, the missing mass vanishes, and $`z=\tanh^2(\ell/2)`$ gives (2). On the two orientations of an unordered edge the portion of traffic with positive log ratio is $`(1+\sqrt z)/2`$ if there is no tie. Ties have vanishing mass.

In fact the tangent argument gives $`\psi(z)\to c`$ in $`L^1`$, since its nonnegative expectation converges to $`c`$. Consequently $`\sigma_*=\sigma-o(A)`$, $`H(0)=K-o(K)`$ and $`H(B)=o(K)`$ by saturation of the entropy budget. Integrating absolute deviations over time and using the constant stationary total traffic gives
```math
        \int_0^B |{-H'(s)}-K/B|\,ds=o(K).
```
A persistent mixture of distinct local absolute log ratios at positive fractions of the traffic cannot attain (1). This is stronger than merely requiring the correct mean entropy per jump. It does not force an integer ratio for general chains.

## 6. What a noninteger solution would have to do

Suppose $`\sigma=o(K)`$. For irrational $`q=(1+u(c))/(1-u(c))`$, [the local game theorem](GAME.md) excludes concentrating the possible destinations of a typical jump on a fixed number of choices. At the level of a single local game, countably many destinations and finite entropy do suffice.

For **every noninteger** $`q`$, including rational ones, [the route theorem](ROUTES.md) requires exponentially many choices of reduced route on any fixed positive fraction of the jumps. Even a list based on the two endpoints and the exact time of the next jump cannot decode the reduced path with high probability at a small positive exponential list rate. This excludes devices resembling a tree out to distances of order $`K`$. It still allows a large number of different paths to merge at the same endpoint.
