# A zero-one criterion for a lower endpoint of the common law

[Counting disagreements](SYNCHRONY.md) · [The common law](LAW.md) · [Ascending strings](OPPOSITE.md)

## 1. An integer distance and a visit test

Start with just the full two-value Poisson boundary of a symmetric, finitely supported generating walk, with $`q>1`$, $`p=1/(q+1)`$ and $`u=1-2p`$. Put $`H_g=\log_q K_g`$ on its compact support $`X`$, with $`K_g=d\nu_g/d\nu`$ and $`\nu_g=g_*\nu`$. Use
```math
       r(g)=-\min_X H_g=\max_X H_{g^{-1}},\qquad
       D(g)=-\int H_g\,d\nu,\qquad V(g)=r(g)-D(g)\ge0.
```
Thus on the right walk we use the largest log ratio for the **inverse** displacement. Equivalently one could use the maximum of $`H_g`$ and the left walk with the inverse positions. No symmetry of the range of $`H_g`$ is assumed in defining this test.

Every supported step changes $`r`$ by one in absolute value. The signs change by one and their parity at any one vertex is fixed. Decreasing $`r`$ requires a positive increment for **all** minimizing directions at the current vertex. Each has total weight $`p`$ of positive steps. Define
```math
              \delta(g)=p-\sum_{s:\ r(gs)< r(g)}\mu(s)\ge0.
```
Call a visit at $`g`$ marked when $`\delta(g)>0`$. Equivalently some two minimizing directions disagree on an outgoing edge. For a simple walk with $`k`$ positive choices among $`d`$, a visit is marked if fewer than $`k`$ neighbors bring $`r`$ down. The mark depends on the current vertex and does not require choosing an endpoint of the sampled path.

**Theorem.** The following are equivalent.

1. Starting at identity there is positive probability of only finitely many marked visits.
2. Starting at identity the expected total number of marked visits is finite.
3. $`V`$ is bounded on the entire group.
4. [Eventual agreement](SYNCHRONY.md#1-from-eventual-agreement-to-compactness) holds for every fixed pair in the support, and the common law of $`B_\xi`$ is bounded below.
5. Eventual agreement holds and $`\inf_g\nu\{H_g=-r(g)\}>0`$.

In this case $`r(g)=r(g^{-1})`$ and $`r(x^{-1}y)`$ is a proper integer metric after equal laws are identified. Write $`b`$ for the least value of the common law. For the walk $`Z_i`$ started at $`g`$,
```math
           2\mathbb E_g\sum_{i\ge0}\delta(Z_i)=-b-V(g),\qquad
                    V(Z_n)\longrightarrow -b\quad\text{a.s.}\qquad\text{(1)}
```
The counts have uniformly exponential tails over starting points. Otherwise marked visits occur infinitely often almost surely from every starting point.

## 2. From a positive chance to a simultaneous bound

Let $`\mathcal P`$ be right averaging by $`\mu`$. Then
```math
        (\mathcal P-I)r=u+2\delta,\quad
        (\mathcal P-I)D=u,\quad
        (\mathcal P-I)(H_\xi+r)=2\delta,
```
where $`H_\xi(g)=H_g(\xi)`$. For every fixed $`\xi`$ the last function is nonnegative. Stop the walk on reaching the $`j`$-th marked visit, for each $`j`$. The stopped nonnegative submartingale $`(H_\xi+r)(Z_n)`$ has bounded means, since each accumulated drift is at most $`2p`$ and occurs at most $`j`$ times before stopping. It converges almost surely. On the event $`F`$ of only finitely many marked visits, the unstopped sequence therefore converges to a finite limit and, being integer valued, is eventually constant.

For each fixed pair $`\xi,\eta`$, the two eventual constants imply eventual agreement on $`F`$ up to a null set. Suppose $`\Pr(F)=a>0`$. The probability of eventual agreement is thus at least $`a`$ for **every pair**. After conditioning on any prefix, eventual agreement is the same question for the remaining independent walk and the two directions translated by the inverse prefix. Hence its conditional probability remains at least $`a`$. The conditional probabilities converge to its indicator. This proves almost sure eventual agreement for each pair.

We may now use the [symmetric kernel](SYNCHRONY.md#3-a-symmetric-kernel-from-limiting-differences) and [its common law](LAW.md). For each fixed $`\xi`$ the conditional means of $`B_\xi`$ on prefixes are $`H_{Z_n}(\xi)+D(Z_n)`$ and converge almost surely to $`B_\xi(z)`$ at the walk observation $`z`$. On $`F`$ this implies convergence of $`V(Z_n)`$ to a finite limit, by subtracting these means from the preceding nonnegative sequence for one fixed direction.

By Fubini, for almost every path in $`F`$ we have
```math
                    B_\xi(z)\ge-\lim_n V(Z_n)
                   \qquad\text{for }\nu\text{-almost all }\xi .
```
For almost every path the law in $`\xi`$ on the left is the common law, by symmetry and since $`z`$ has marginal $`\nu`$. Intersecting these full probability statements with the **positive** probability event $`F`$ proves a finite lower bound for the common law. This proves 1 implies 4. It also explains why the argument cannot replace the full boundary by an arbitrary stationary observation.

## 3. Uniform control and the exact mean

Under 4, the lattice property gives positive mass $`c`$ at $`b`$. All the conditional means satisfy $`H_g(\xi)+D(g)\ge b`$. Taking the minimum shows $`0\le V(g)\le-b`$, proving 3. Conversely if $`V`$ is bounded, the drift identities give
```math
            2\mathbb E_g\sum_{i< n}\delta(Z_i)
                      =\mathbb E_g V(Z_n)-V(g)\le\sup V.
```
The positive values of $`\delta`$ are bounded away from zero by finiteness of the step set. This gives 2 and a uniform mean bound from all starts. Clearly 2 implies 1. The uniform mean bound implies exponential tails for the count by applying Markov's inequality at twice a common mean bound, rounded up, and restarting after each such number of marked visits.

With $`F`$ now conull from identity, the limiting inequality in Section 2 forces $`\lim V(Z_n)\ge-b`$ almost surely. We have the reverse bound everywhere. Convergence from any reachable point follows by conditioning on a prefix. Passing to the limit by bounded convergence gives (1). If 1 fails, a positive chance of finitely many marked visits at any other start would imply a positive chance from identity by accessibility.

## 4. Extremal heights

By [the fluctuation identity](LAW.md#1-a-fluctuation-identity) both extremes of $`H_g`$ have equal absolute value under 4, so $`r(g)=r(g^{-1})=\|H_g\|_\infty`$. Properness is [the bounded entropy result](PROPER.md). Take $`\xi`$ at the positive extreme. At almost every $`z`$ with $`B_\xi(z)=b`$ the change of variables gives $`H_g(\xi)+H_g(z)\le0`$. Hence $`H_g(z)=-r(g)`$, proving 5 with lower bound $`c`$. Conversely under 5 the centered heights are uniformly bounded in $`L^2`$ by [compactness](SYNCHRONY.md). The centered height takes the value $`-V(g)`$ on the minimizing set of uniformly positive mass, forcing 3.

For any ascending word of length $`n`$ and product $`g`$, necessarily $`r(g)=n`$. Its normalized weight $`q^n\nu(C_w^+)`$ is the mass of the minimizing set. Thus the visit test supplies all the hypotheses of the [minimum word theorem](OPPOSITE.md). In the simple walk case one can now extract a descending tree from a finite word almost surely. The theorem here does not assume that the set of such trees is finite.

For a finite product of regular trees, $`r`$ is the sum of coordinate distances. A visit is marked precisely when at least one coordinate is at its origin. The projected walks are transient with finite mean holding times, in agreement with (1). The [line of edge lamps](LAMPS.md) fails eventual agreement, so in that example the marked visits necessarily continue forever. Neither alternative is itself an obstruction to integer ratios.
