# Where can a boundary decision change?

[Reciprocity](RECIPROCITY.md) · [Integrality in hyperbolic groups](ARITHMETIC.md)

## 1. Hypothesis and conclusions

Use a symmetric finitely supported generating law $`\mu`$ with the two Poisson likelihood ratios $`q,1/q`$ of [the reciprocity theorem](RECIPROCITY.md), $`q>1`$. Keep the notation $`p=1/(q+1)`$, $`u=1-2p`$, $`\nu_x=x_*\nu`$, and $`A_e`$ the high event of a directed edge $`e=(x,xs)`$. Events are identified modulo null sets. Write
```math
                    f_A(z)=\nu_z(A).
```
Throughout this note impose the **additional hypothesis**
```math
       f_{A_e}(z)\notin(p,1-p)\qquad\text{for every }e,z.\qquad\text{(1)}
```
The two values of a *derivative* do not directly imply (1) for a probability measured at another point.

Call the unordered pair of an event $`A_e`$ and its complement a wall. Let $`H_A`$ be the subgroup of $`G`$ preserving $`A`$ with its orientation. It has index at most two in the wall stabilizer.

**Results under (1).**

1. The side $`\sigma_A(z)=\mathbf1_{\{f_A(z)\ge1-p\}}`$ changes exactly at edges of that wall. Two walls can have a nonzero reciprocal response only if their stabilizers are commensurable, meaning the intersection has finite index in both.
2. The responses are given by orthogonal projections of cut gradients to harmonic gradients on suitable Schreier graphs.
3. If even **one** wall has finite stabilizer, $`G`$ is word-hyperbolic. In particular $`G`$ is virtually free and $`q`$ is an integer.

## 2. Changes of side and response

Across $`e=(x,xs)`$, the signed probability difference is
```math
                  \nu_{xs}-\nu_x=(q-1/q)(\mathbf1_{A_e}-p)\nu_x .
```
Its total positive mass is $`u`$. Only $`A_e`$ attains an increase of $`u`$, since the density is strictly positive there and strictly negative elsewhere. By (1) any change of side must give this full increase or its negative. Conversely $`f_{A_e}`$ increases from $`p`$ to $`1-p`$. This proves the first assertion about sides.

Fix orientations $`A,B`$ for two walls, choosing either member, both of which occur by edge reversal. Define
```math
                 u R(A,B)= f_A(ys)-f_A(y),\qquad B=A_{(y,ys)} .
```
This is independent of the chosen edge by [reciprocity](RECIPROCITY.md). Indeed for any edge with high event $`A`$, the same expression is the increase of $`f_B`$ there. Thus $`R(A,B)=R(B,A)`$, it changes sign on reversing just one orientation, and $`R(A,A)=1`$. For native events at $`x`$ this is the covariance divided by $`p(1-p)`$.

## 3. A finite cut on a possibly infinite quotient

Take the graph of left cosets $`H_A\backslash G`$ with the right steps and weights $`\mu`$. Both $`f_A`$ and $`\sigma_A`$ descend. The edges on which $`\sigma_A`$ changes form a finite set in this graph. Indeed for each generator $`s`$, the set of $`x`$ with $`x A_{(1,s)}=A`$ is empty or one left orbit of $`H_A`$. The same holds with the complement.

Use gradients $`d v(x,s)=v(xs)-v(x)`$ with energy $`\|dv\|^2=\frac12\sum_{x,s}\mu(s)|dv(x,s)|^2`$ on this graph. Let $`P`$ be the Markov operator. Then
```math
                         P^n\sigma_A\to f_A
```
pointwise. Along the walk from every start the conditional probability $`f_A(X_n)`$ tends to the actual boundary indicator by martingale convergence, so the same holds for $`\sigma_A(X_n)`$.

The gradients of $`P^n\sigma_A`$ have norms bounded by the initial norm. For a function $`v`$ constant across all but finitely many edges, $`b=(I-P)v`$ has finite support, and
```math
                 \|d(Pv)\|^2-\|dv\|^2=-\langle b,(I+P)b\rangle\le0
```
by summation by parts. Thus $`d f_A`$ has finite norm. It is the orthogonal projection of $`d\sigma_A`$ onto the space of finite-energy harmonic gradients. Indeed $`d f_A`$ is orthogonal to gradients of finitely supported functions by harmonicity. Each $`P^n\sigma_A-\sigma_A`$ is finitely supported, and its gradient converges weakly by boundedness and pointwise convergence. Hence $`d f_A-d\sigma_A`$ lies in their closed gradient span. Reading the projection at an edge with event $`B`$ gives $`uR(A,B)`$.

If $`R(A,B)\ne0`$, the edges with event $`B`$ all have this same nonzero gradient. For any one of these edges all its translates by $`H_B`$ have event $`B`$. They give $`[H_B:H_B\cap H_A]`$ distinct labeled edges of the coset graph. Finite energy forces this index to be finite. Interchanging the two events gives the other index.

In particular at a vertex the step events split into classes according to commensurability of stabilizers. The total weight of the high steps within **each** class equals $`p`$ times its total step weight almost surely. Indeed the weighted sum of all the centered indicators is zero by stationarity. The partial sums are pairwise orthogonal by the covariance identity and the index result. Each must therefore be zero.

## 4. One finite wall suffices

Suppose one stabilizer is finite. Consider the family $`\mathcal F`$ of all walls with finite stabilizer. Each vertex has the same strictly positive total weight of steps from this family by translation. For every $`A`$ from $`\mathcal F`$, the carrier, meaning all endpoints of edges of that wall, is finite by the argument of Section 3 before passing to cosets. The carriers have a uniform bound $`D`$ on diameter in word distance since every wall is a translate of one of the finitely many step walls.

For any fixed such $`A`$,
```math
                       f_A(z)-\sigma_A(z)\to0\quad (z\to\infty).\qquad\text{(2)}
```
To change side the walk must hit the finite carrier. The probability tends to zero by transience and symmetry, for example from decay of the Green kernel since $`\rho=2\sqrt q/(q+1)<1`$ by [the two-value theorem](CONVERSE.md). One can first sum the operator-norm bound for large times, then use finite range at the remaining times.

Let $`L(x,y)`$ be the number of walls of $`\mathcal F`$ on which their sides differ. This is finite, invariant by simultaneous translation, and at most word distance. We claim
```math
                             L(1,z)\to\infty\quad (z\to\infty).\qquad\text{(3)}
```
Otherwise pass to a sequence going to infinity with at most $`M`$ differing sides and a coordinatewise limit of the side indicators. The limiting assignment differs from the one at identity in at most $`M`$ places. By (2) it is the limit of the corresponding event probabilities. At **every** vertex the balance identity at the end of Section 3 holds for the finite-stabilizer steps under each $`\nu_z`$ because the measures are equivalent. It therefore holds for the limiting assignment, with the indicators taking values zero or one. There must be an outgoing finite-stabilizer step whose high event is assigned one at every vertex. Taking it flips just that one side, from zero to one for its high event, so decreases the number of discrepancies with the limiting assignment by exactly one. This cannot continue after $`M`$ such steps. This proves (3).

Choose an integer $`K`$ so that word distance at least $`K`$ implies $`L>2D+2`$. Consider a geodesic side of any triangle and a point on it at least $`K`$ edges from either endpoint, rounding to a vertex. Take a subsegment of length $`K`$ around this vertex. More than $`2D+2`$ distinct walls in $`\mathcal F`$ occur an odd number of times on the subsegment. At most $`2D+2`$ of them can also have occurrences elsewhere on the whole geodesic. Such a wall must use an edge among the first or last $`D+1`$ of the subsegment, by the carrier diameter bound and geodesicity. Some finite wall thus separates the endpoints of the entire side and has an edge within $`K`$ of the given vertex. The path on the other two sides must use that wall, within distance $`K+D+1`$ of the vertex. Points near the endpoints are already close to the other sides. This gives uniformly thin triangles. Applying [the arithmetic theorem](ARITHMETIC.md) finishes the proof. $`\square`$

The extra gap and finite-stabilizer conditions play different roles. The first converts decisions into cuts. The second supplies a uniform diameter bound for enough cuts. In a product of trees, edges moving in one coordinate have walls preserved by all the other factors, so the finite-stabilizer assumption cannot simply be inferred from spectral equality.
