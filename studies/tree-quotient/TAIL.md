# A sharp change in the tail detects a graph with bottlenecks

[Common law and its recurrence](LAW.md) · [Finiteness by distinct events](DECAY.md)

## 1. Counting distinct starting laws

Use a symmetric finitely supported generating walk, with the two step likelihood ratios $`q,1/q`$ on its full Poisson boundary, $`q>1`$. Identify starting points with the same boundary law. The resulting vertex set $`Y`$ consists of the distinct $`\nu_g`$, with an edge between $`\nu_g,\nu_{gs}`$ for every supported step $`s`$. A directed edge defines a clopen event $`A`$ where the ratio from its initial to its final law is $`q`$. Use $`o=\nu`$, $`f_A(v)=\nu_v(A)`$, writing $`\nu_v`$ also for the law at a vertex $`v`$. We distinguish the following condition from [counting distinct events at a fixed law](DECAY.md).

**Finitely many ambiguous laws.** For each fixed step event $`A`$ and each $`\epsilon>0`$, only finitely many distinct $`v\in Y`$ have $`f_A(v)\in[\epsilon,1-\epsilon]`$.

**Theorem.** This condition is equivalent to each of the following, where the kernel is the one in [the limiting difference construction](SYNCHRONY.md), and $`P_n`$ its common probabilities at $`c+2n`$.

* Eventual agreement holds for every fixed pair and $`\liminf_{n\to\infty}q^nP_n<\infty`$.
* Eventual agreement holds for every fixed pair and $`P_n=Cq^{-n}`$ for all sufficiently large $`n`$, with $`C>0`$.

When these hold the kernel is also bounded below, the probability of a disagreement after time $`n`$ decays exponentially uniformly in the pair, $`q`$ is an integer, and the graph of laws is locally finite and quasi-isometric to a tree. Thus, under eventual agreement, there are only two possibilities for the normalized masses at large positive levels. They eventually become a positive constant, or tend to infinity. The latter occurs for two or more active tree factors. The tree geometry here concerns the graph $`Y`$ of starting laws.

## 2. From the tail to finiteness

Assume eventual agreement. Put $`p=1/(q+1)`$ and use the notation of [the level recurrence](LAW.md#3-the-distribution-at-a-specified-step). When $`\xi`$ is high on a fixed step $`s`$, write $`A_n`$ for the mass of $`z`$ high on $`s`$ with $`B_\xi(z)=c+2n`$. This is independent of $`\xi`$ in that high set. Write $`b_n=P_n-A_n\ge0`$. We have
```math
                 q^{n+1}A_{n+1}-q^n A_n=(1-1/q)q^n b_n .
```
Finite lower limit for $`q^n P_n`$ bounds the nondecreasing sequence $`q^n A_n`$ above, hence
```math
                            \sum_{n\ge0}q^n b_n<\infty .\qquad\text{(2)}
```

Suppose $`A=\{H_s=1\}`$ remains ambiguous along infinitely many distinct laws. By [properness](PROPER.md) we may choose $`g`$ among them with $`D=D(\nu_g\Vert\nu)/\log q`$ arbitrarily large. Write $`\epsilon`$ for the common lower bound on both probabilities. Sample independently $`\xi=gx,z=gy`$ with $`x,y\sim\nu`$. Then
```math
    H_g(\xi)=-H_{g^{-1}}(x),\quad H_g(z)=-H_{g^{-1}}(y),\quad
    B_\xi(z)=B_x(y)+H_g(\xi)+H_g(z).
```
The first two variables differ from $`D`$ by uniformly tight errors, by the bounded second moments of the centered heights in [the kernel construction](SYNCHRONY.md#3-a-symmetric-kernel-from-limiting-differences) and reciprocity. The same holds for the last variable about $`2D`$. Choose $`L`$ independent of $`g`$ so that
```math
     \xi\in A,\quad z\notin A,\quad |B_\xi(z)-2D|\le L,\quad
                   H_g(z)\le D+L
```
has probability at least $`\epsilon^2/2`$. This uses independence for the two sign tests and a union bound for the errors.

Fix one such high $`\xi`$ with conditional probability at least $`\epsilon^2/2`$ for the remaining conditions. Change only the law of $`z`$ back to $`\nu`$. Its density cost on the event is at most $`q^{D+L}`$. Thus
```math
            \sum_{|c+2n-2D|\le L} b_n
                        \ge (\epsilon^2/2) q^{-D-L}.\qquad\text{(3)}
```
Multiplication by $`q^n`$ within this bounded width contradicts (2) as $`D\to\infty`$. Changing **only one** of the two laws is essential for this exponent. Translating the initial step proves finiteness for every directed edge.

## 3. From finiteness to a graph with finite separating sets

Assume finitely many ambiguous laws, without assuming eventual agreement. For an event $`A`$ use the side $`\sigma_A(v)=\mathbf1_{\{f_A(v)>1/2\}}`$. The set $`C_A`$ of endpoints of edges on which this side changes is finite, since the likelihood ratios require both endpoints to be bounded away from certainty. It contains both endpoints of every edge defining $`A`$, where the probabilities are $`p,1-p`$. There are only finitely many event orbits under translation. Thus sizes and graph diameters of the $`C_A`$ are uniformly bounded, say by $`M`$.

The graph is locally finite. At every neighbor of $`o`$ the probability of a single fixed generator event and its complement are both at least $`p/q`$. Finiteness therefore applies, and the group acts transitively.

Write $`d`$ for graph distance and $`D(v,w)=D(\nu_v\Vert\nu_w)/\log q`$ for the symmetric divergence. Starting with any representative of $`v`$ and running the group walk, the probability that the law after $`n`$ steps is a specified $`w`$ is at most
```math
                 \rho^n,\qquad \rho=2\sqrt q/(q+1)<1.
```
Indeed choose a direction at which the log ratio from $`v`$ to $`w`$ is nonnegative, possible by normalization. At that fixed direction the successive height changes on the walk are independent signs with positive probability $`p`$ for the $`+1`$ outcome. Apply Markov's inequality to $`q`$ to the power of half their sum. No Markov property on $`Y`$ is assumed.

The probability martingale for $`A`$ converges to its indicator, so if the limiting bit differs from the initial side the path must meet $`C_A`$. Summing the preceding bound from the first possible time gives
```math
               |f_A(v)-\sigma_A(v)|\le M \rho^{d(v,C_A)}/(1-\rho).\qquad\text{(4)}
```
This also proves the condition of [finitely many ambiguous events](DECAY.md). Indeed an ambiguous event at $`o`$ must have its defining edge within a uniformly bounded distance of $`o`$ at each fixed tolerance. Use local finiteness. In particular $`q`$ is integral by that theorem.

For clarity we record the distance comparison used next. For a directed edge $`(v,w)`$ of event $`A`$,
```math
               D(a,w)-D(a,v)=1-2 f_A(a).
```
It follows that for a uniform constant $`L`$,
```math
                         d(a,v)-L\le D(a,v)\le d(a,v).\qquad\text{(5)}
```
For the lower bound use [the descending path argument](DECAY.md#5-a-graph-of-measures-and-its-distance). At $`v`$ far from $`a`$, (4) and $`v\in C_A`$ put all the outgoing event probabilities under $`\nu_a`$ exponentially close to zero or one. Their weighted mean using any representative of $`v`$ is $`p`$. Follow a move of probability near one, decreasing $`D(a,\cdot)`$ by at least $`1/2`$ until entering a fixed ball. The errors from unit decrease are summable uniformly since $`d\ge D`$ and the successive values of $`D`$ are separated by at least $`1/2`$. Finish inside the ball.

In a geodesic from $`a`$ to $`v`$, at most $`L`$ edges have nonpositive increment of $`D(a,\cdot)`$, and at most $`L`$ have nonnegative increment of $`D(v,\cdot)`$, by (5). On every other edge with event $`A`$ the endpoints $`a,v`$ of the whole geodesic have opposite $`A`$-sides. For a long geodesic choose such an edge within $`2L+3`$ of its midpoint. Every path from $`a`$ to $`v`$ meets its $`C_A`$, so passes within $`2L+3+M`$ of the midpoint. For short geodesics an endpoint suffices. This gives the bottleneck property also for the graph with unit intervals as edges, by adjusting the bound for the endpoint intervals. [Manning's Theorem 4.6](https://arxiv.org/pdf/math/0303380#page=18) yields the quasi-isometry to a tree.

## 4. Exact tails from the separating sets

For a direction $`\xi`$ write $`H_v(\xi)=\log_q(d\nu_v/d\nu)(\xi)`$ on $`Y`$. For any vertex $`v`$,
```math
           H_v(\xi)=\lim_j\big(D(a_j,o)-D(a_j,v)\big)\qquad\text{(6)}
```
along some $`a_j`$ with $`\nu_{a_j}`$ converging weakly to the unit mass at $`\xi`$. Indeed such a sequence exists at almost every direction by probability martingale convergence applied to a countable clopen basis and at every point of the support by approximation. The difference integrates the continuous function $`H_v`$.

If the $`A`$-bit of $`\xi`$ differs from $`\sigma_A(o)`$, then $`a_j`$ and $`o`$ have different sides for large $`j`$. Every shortest path between them passes through $`C_A`$. If $`v\in C_A`$, (5) and (6) give
```math
                         H_v(\xi)\ge d(o,v)-2M-L .\qquad\text{(7)}
```
For any pair $`\xi,\eta`$ disagreeing on an edge taken from $`v`$, at least one of them satisfies (7) for this $`v`$. At time $`n`$ each of these two fixed heights has probability at most $`q^{(2M+L)/2}\rho^n`$ of reaching even $`-2M-L`$. Thus the disagreement probabilities are summable with uniform exponential tails in **time**, giving eventual agreement.

Consequently [the kernel](SYNCHRONY.md) exists. For any fixed $`\xi`$, along almost every walk with limiting observation $`z`$ and successive laws $`v_n`$, we have
```math
                      H_{v_n}(\xi)+D(v_n,o)\longrightarrow B_\xi(z)
```
by the conditional expectation identity there. By (5), (6) and the triangle inequality the left side is always at least $`-2L`$. If $`\xi,z`$ have different signs on a step at $`o`$, its event $`A`$ has $`o\in C_A`$. For each sufficiently large $`n`$, $`v_n`$ has the $`A`$-side of $`z`$, by probability martingale convergence. Hence for large $`j`$ every shortest path from $`v_n`$ to $`a_j`$ passes within $`M`$ of $`o`$. Thus
```math
          D(a_j,o)-D(a_j,v_n)+D(v_n,o)\le 2M+L.
```
Take the two limits in order. On disagreement at the root the kernel is bounded above by $`2M+L`$. Therefore $`b_n`$ in Section 2 vanishes for every sufficiently large $`n`$. The recurrence gives $`P_{n+1}=P_n/q`$ thereafter. The constant is strictly positive since $`q^n A_n`$ is nondecreasing and some $`A_n>0`$. This proves the claimed equivalence and the stronger conclusions. $`\square`$

For two tree factors, each individual centered common path length has a geometric upper tail on its integer lattice. The convolution has normalized masses growing linearly, by summing over the two contributing depths. Moving in one factor leaves a decision in the other ambiguous at infinitely many distinct laws. This is consistent with the dichotomy and explains why the law count is a stronger restriction than the event count.
