# Either reciprocal-rank square sums diverge or every row drops at least as fast as reciprocal rank

[Square sums](SQUARES.md) · [Finite ambiguity on components](DECAY.md)

## 1. A dichotomy

Under the finite symmetric generating walk and two-value Poisson boundary hypotheses, fix an event $`A`$ and sort $`|R(A,E)|`$ in decreasing order over **distinct** events $`E`$. Define $`r_j(A)`$ precisely as the supremum over sets of $`j`$ distinct events of their minimum absolute response, or zero for an empty list of such sets. This allows infinitely many values above a threshold.

Then exactly one of the following occurs.

* For some $`A`$, $`\sum_{j=1}^\infty r_j(A)^2/j=\infty\quad\text{(1)}`$.
* There is a constant $`C<\infty`$ such that for every $`A,j`$, $`r_j(A)\le C/j\quad\text{(2)}`$, and $`q`$ is an integer.

Thus any noninteger example must have at least one row with the divergence (1). Finiteness of the sum for all rows would suffice even when testing an initial bound like $`O((\log(2+j))^{-2/3})`$. Conversely the conclusion (2) is sharp in order even on one regular tree, by counting its levels.

## 2. Retain all places where the event could change

Suppose no row has (1). In particular every row tends to zero off finite sets. As in [the square-sum proof](SQUARES.md#2-two-uses-of-the-row-bound) a nonzero response requires commensurable event stabilizers. Fix $`A`$, set $`W=H_A\backslash G`$ and write $`P_0`$ for the whole walk on $`W`$. Call an edge active if its event has stabilizer commensurable with $`H_A`$. This is well defined on the quotient since $`H_A`$ preserves that class. On every other edge $`f_A`$ has zero gradient. Let $`V`$ consist of the vertices of $`W`$ incident to active edges, allowing **all** active components.

There is a constant $`\gamma>0`$ independent of $`A`$ with
```math
                \gamma\sum_{z\in V}|w(z)|^2
                          \le \langle w,(I-P_0)w\rangle\qquad\text{(3)}
```
for finitely supported real $`w`$. Indeed lift an active component to a component $`U`$ in the group and keep only its edges. The projected component is the quotient of $`U`$ by $`J=H_A\cap\mathrm{Stab}(U)`$. The spectral argument in [Section 3 of the component proof](DECAY.md#3-uniform-escape-in-the-quotients) applies to this $`J`$ even if $`A`$ itself labels no edge of $`U`$. Every event of $`U`$ has finite orbit under $`J`$ by commensurability. The averaged height descends by the same finite partition argument for paths from $`o`$ to $`jo`$, $`j\in J`$. The drift is at least $`u\min_s\mu(s)`$ by separate balance. This proves the common bound on each component. Sum, keeping only active edge energies.

## 3. A distribution bound for the Green column

For every $`y\in W`$ and $`t>0`$,
```math
                |\{x\in V:G_0(x,y)\ge t\}|\le 1/(\gamma t),\qquad\text{(4)}
```
where $`G_0=\sum_{n\ge0}P_0^n`$. For the proof use the Green column $`g`$ at $`y`$ killed outside a finite set, extended by zero. Put $`w=\min(g,t)`$. By scalar monotonicity and the contraction bound on this truncation,
```math
       \gamma\sum_V w^2\le\langle w,(I-P_0)w\rangle
                 \le\langle w,(I-P_0)g\rangle=w(y)\le t.
```
Pass to an exhaustion and use monotone convergence of the truncated squares, giving (4). The usual finite inverse exists as in [the earlier Green argument](SQUARES.md#3-restrict-the-green-function-not-the-observation). In particular $`V`$ is nonempty and (3) forces $`W`$ infinite. Symmetry gives the same estimate with either variable ranging over $`V`$.

Let $`v=f_A(1-f_A)`$ and
```math
              b(x)=(I-P_0)v(x)=\sum_s\mu(s)|f_A(xs)-f_A(x)|^2.
```
This nonnegative function vanishes outside $`V`$. Its decreasing rearrangement $`b_j^*`$ on $`V`$ satisfies
```math
                          \sum_{j\ge1} b_j^*/j<\infty.\qquad\text{(5)}
```
Indeed for each label the corresponding squared gradients, on the whole of $`W`$, are $`u^2 R(A_s,x^{-1}A)^2`$ by translation and reciprocity. Those indices $`x^{-1}A`$ are distinct. The sum of the $`j`$ largest entries of a nonnegative sum is at most the sum of the corresponding partial sums. Apply summation by parts with decreasing weights $`1/j`$, and use the assumed convergence for the finitely many $`A_s`$.

Along the original walk the posterior converges to its bit. Therefore $`v=G_0 b`$ pointwise, by telescoping with nonnegative terms. This potential vanishes at infinity on $`V`$. To see this, discard all but the $`N`$ largest entries of $`b`$. Their contribution tends to zero by (4), and the remaining contribution is bounded uniformly in $`x`$ by
```math
                   \frac1\gamma\sum_{j\ge1}\frac{b_{N+j}^*}{j}
                                \longrightarrow0\qquad\text{(6)}
```
by rearrangement, (5) and dominated convergence. This reasoning needs no bound on the norm of $`P_0`$ strictly below one on $`W`$.

It follows that the ambiguity for $`A`$ vanishes on every retained quotient in which $`A`$ occurs. Repeating for each event proves exactly the component hypothesis used [from (3) of the finite-ambiguity argument onward](DECAY.md#3-uniform-escape-in-the-quotients). Hence $`q`$ is an integer.

## 4. Self-improvement of the response bound

Round $`f_A`$ to its side at $`1/2`$. Any edge in $`W`$ where the side changes is active, and both endpoints must have probabilities bounded away from zero and one by the step ratios. The endpoints of all these changes thus make a finite set $`F_A\subset V`$ by Section 3. Since the posterior converges to the bit along the full walk, at any $`x`$ the probability of a bit different from the initial side is at most the probability of hitting $`F_A`$. In particular
```math
                 v(x)\le \sum_{y\in F_A}G_0(x,y).
```
On $`V`$ the right hand side has at most $`C_A/t`$ entries at least $`t`$, by (4) and the finite union bound. An edge change in $`f_A`$ has size at most
```math
             (q-1)\min(f_A(x),1-f_A(x))\le2(q-1)v(x),
```
by the bounds for density ratios applied to the event and its complement. Outside $`V`$ all such changes are zero. Therefore on every orbit $`G A`$, for each label $`s`$ the entries
```math
                     |R(A_s,x^{-1}A)|=|f_A(xs)-f_A(x)|/u
```
satisfy (2). There are only finitely many event orbits and generator labels. Translation gives the claim uniformly on all rows. Since (2) precludes (1) this proves the dichotomy. $`\square`$

For the tree sharpness claim, from a vertex $`j`$ edges back on the original side of an edge the probability of its forward cylinder is $`p q^{-j}`$ by the tree hitting probability. The change across an edge directed one further step away is $`p(1-1/q)q^{-j}`$. There are $`q^{j+1}`$ choices at that depth with distinct forward events. This supplies a matching reciprocal-rank lower bound.

The Green estimate here is an elementary truncation of a potential. The point of the dichotomy is that it applies on a subset selected by **one commensurability class** and that the same estimate recovers a sharper bound than its input. No argument here excludes (1) for general groups.
