# Counting each different event once in the response energy

[The finite-ambiguity argument](DECAY.md) · [Reciprocity](RECIPROCITY.md)

## 1. Criterion

Under the finite symmetric generating walk and two-value Poisson boundary hypotheses of [the preceding theorem](DECAY.md), let $`\mathcal E`$ be the set of events $`A_e`$ on all directed edges, identifying equal events modulo null sets. If $`E`$ labels the edge from $`x`$ to $`xs`$, put
```math
           R(A,E)=\frac{f_A(xs)-f_A(x)}u,\qquad f_A(x)=\nu_x(A).
```
The matrix is well defined and symmetric, and simultaneous translation of both events preserves it.

**Theorem.** If
```math
                    \sum_{E\in\mathcal E} R(A,E)^2<\infty\qquad\text{(1)}
```
for every $`A`$ then $`q`$ is an integer. It is enough to check one row from each of the finitely many event orbits. In particular, an upper bound on the operator norm on $`\ell^2(\mathcal E)`$ suffices. There is no requirement that the operator be positive.

This allows infinitely many different directions of probability $`p`$ at the original vertex. For instance in the [walk with lamps on edges](LAMPS.md), each individual lamp gives tree directions of the same native probabilities. Distinct lamps have zero cross response. On one tree the changes for a fixed cylinder event decay geometrically with distance from its defining edge, with ratio $`1/q`$ per level and order $`q^j`$ edges at level $`j`$. The observations by the tree limits have the full entropy there: the pointer is recurrent, the choices in each lamp are independent uniform, and conditioning on the pointer path gives the independent tree hitting laws. Moving the start one step changes just the law of the crossed lamp by the tree ratios. The entropy lower bound from these observations equals the computed walk entropy. As in [the last part of the circle classification](ARCS.md#4-the-partition-case), equality forces the observed densities to be those of the full boundary.

## 2. Two uses of the row bound

For $`R(A,E)\ne0`$ the $`H_A`$-orbit of $`E`$ must be finite by (1), since every term there has the same nonzero value. Switching $`A,E`$ gives commensurability of the stabilizers. We may thus carry out the [separation by classes](DECAY.md#2-working-in-one-class) and the proof of [the uniform spectral gap on the retained quotients](DECAY.md#3-uniform-escape-in-the-quotients). Neither step of that argument needs finite ambiguity once this commensurability implication is available.

Write $`P_0`$ for the original walk, $`U`$ for a component of retained edges, $`P`$ for the walk on $`U`$ holding on omitted labels, $`L`$ for the translations preserving this component and its class, and $`J_A=H_A\cap L`$, as there. Fix any event $`A`$ occurring in $`U`$. Write
```math
                          W=H_A\backslash G,\qquad V=J_A\backslash U.
```
The second graph injects into the first. On that subset the retained walk has norm at most $`r<1`$ on $`\ell^2(V)`$. We do **not** assume this on the whole of $`W`$.

The second use of (1) is the exact energy identity on $`W`$. Let $`A_s=A_{(1,s)}`$. By symmetry of $`R`$ and translation invariance,
```math
 \sum_{H_A x\in W}\sum_s\mu(s)|f_A(xs)-f_A(x)|^2
        =u^2\sum_s\mu(s)\sum_{E\in G A}R(A_s,E)^2<\infty.\qquad\text{(2)}
```
Indeed the correspondence $`H_A x\mapsto x^{-1}A`$ is a bijection onto this orbit. The quotient retains all step labels even in the presence of parallel edges and loops.

## 3. Restrict the Green function, not the observation

On $`W`$ put $`v=f_A(1-f_A)`$ and $`b=(I-P_0)v`$. Harmonicity gives
```math
                   b(x)=\sum_s\mu(s)|f_A(xs)-f_A(x)|^2,
```
so $`b\ge0`$ and $`b\in\ell^1(W)`$. Along the original walk $`f_A`$ converges almost surely to its indicator from every starting point. Therefore $`P_0^n v\to0`$ pointwise, and
```math
                     v(x)=\sum_{y\in W}G_0(x,y)b(y),
                   \qquad G_0=\sum_{n\ge0}P_0^n .\qquad\text{(3)}
```

We claim that for $`x\in V`$, $`G_0(x,y)`$ is bounded uniformly in **both** $`x`$ and $`y`$, and for each fixed $`y`$ it tends to zero as $`x`$ leaves finite sets in $`V`$.

For finitely supported real $`w`$ on $`W`$,
```math
                (1-r)\sum_{z\in V}|w(z)|^2
                        \le\langle w,(I-P_0)w\rangle,\qquad\text{(4)}
```
by retaining just the energy on the edges of $`V`$. For each fixed $`y\in W`$, evaluation at $`y`$ is bounded in this energy norm by comparing to a point of $`V`$ along a finite path and using (4). For $`y\in V`$ the squared evaluation bound is at most $`1/(1-r)`$.

To spell out the Green comparison, kill the walk outside an increasing exhaustion by finite sets. Its Green column at $`y`$ extended by zero has energy equal to its diagonal value there, since the Dirichlet equation in the finite set has source $`\delta_y`$. The squared evaluation bound therefore bounds the diagonal. The finite inverse exists since $`W`$ is connected and infinite. Pass to the increasing limit to get $`G_0(y,y)<\infty`$ at every $`y`$, uniformly for $`y\in V`$. Now for $`x\in V`$, symmetry and the first hit of $`x`$ give $`G_0(x,y)=G_0(y,x)\le G_0(x,x)\le1/(1-r)`$. For each fixed $`y`$, (4) on the same finite Green columns and passage to the limit give
```math
                 (1-r)\sum_{x\in V}G_0(x,y)^2\le G_0(y,y).
```
This proves the claim.

By dominated convergence in (3), $`f_A(1-f_A)`$ tends to zero at infinity in $`V`$. This is exactly the component version needed in [Section 3 of the finite-ambiguity proof](DECAY.md#3-uniform-escape-in-the-quotients). There $`f_A`$ is harmonic for the retained walk by separate balance. Thus the estimates starting with (3) there, the stabilizer argument, the distance comparison and the final segment proof all apply. They give the integer conclusion. $`\square`$

The distinction between the two walks in (3) is important. The full boundary supplies zero limiting variance for the original walk. Simply asserting that deleting other moves preserves the same observation at infinity would leave a gap.

## 4. What is unresolved

The [identity along a random path](PATHS.md) sums squared responses with visiting probabilities. Condition (1) counts distinct events without those weights. An infinite response energy in even one orbit could evade the theorem. No uniform bound on those unweighted sums is assumed in the original equality problem.
