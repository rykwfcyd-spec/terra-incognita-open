# When nearly cancelling predictions cannot force infinite memory

[Binary question](BINARY.md)

## 1. A candidate for forcing an infinite chain

For stationary reversible binary readings let $`x`$ be the internal conditional probability of a change and $`y`$ its value one step later. For a fixed $`0<\eta<4`$ maximize
```math
             \eta \mathbb E(x-1/2)^2-\mathbb E(x+y-1)^2 .         \qquad\text{(1)}
```
Both expectations are determined by the observed four-word probabilities, as in [the binary proof](BINARY.md#2-what-the-four-positions-certify). The objective rewards variance but penalizes failure of adjacent predictions to cancel. An infinite path of varying predictions might appear advantageous.

**Result.** Every four-reading distribution attaining the maximum in (1) has a finite equilibrium realization. The size needed is bounded in terms of $`\eta`$ alone.

## 2. An edge formulation and a positive maximum

Give an edge sign $`e=+1`$ for a color change and $`e=-1`$ otherwise. Set $`u=2x-1`$ and $`v=2y-1`$. Maximize four times (1), namely
```math
             F=(\eta-2)\mathbb E u^2-2\mathbb E uv
```
over laws of $`(u,e,v)`$ in $`[-1,1]\times\{-1,1\}\times[-1,1]`$, symmetric in the two endpoints, with $`\mathbb E[e\mid u]=u`$. The constraints are closed for weak convergence by testing against continuous functions. Conversely each such law works. Use the conditional kernel of $`(e,v)`$ given $`u`$ and carry a fair binary color, flipped for $`e=+1`$. Symmetry of the edges gives reversibility and a stationary independent color. The formulas therefore give a compact optimization with a maximum $`M`$.

It has $`M>0`$. On a path with vertices $`0,\ldots,N`$, give the undirected edge from $`j`$ to $`j+1`$ weight $`\binom{N-1}{j}`$ and sign $`(-1)^j`$. Normalize the two orientations equally and move with probabilities proportional to edge weights. Then
```math
          u_j=(-1)^j(1-2j/N),\qquad
          u_j+u_{j+1}=(-1)^j 2/N.
```
The stationary index has the binomial law with parameters $`N,1/2`$. Thus $`F=\eta/N-4/N^2>0`$ for $`N>4/\eta`$.

## 3. Edge derivatives and the absence of splitting

It helps to use more general marked vertices. Take a symmetric probability flow on signed edges between such vertices, and define $`u`$ at a vertex as its conditional mean sign. Let $`m`$ be the conditional mean of the neighboring $`u`$. Projecting to predictions always gives a feasible law. For any maximizer, on almost every edge with endpoint data $`(u,m),(v,m')`$ we have
```math
 M=(\eta-2)\left(e(u+v)-\tfrac12(u^2+v^2)\right)
            -2uv-2\big((e-u)m+(e-v)m'\big).                      \qquad\text{(2)}
```
Indeed multiply the flow by $`1+t f`$ for a bounded symmetric edge function $`f`$ and renormalize. Before renormalizing, the derivative of the conditional mean sign is $`\mathbb E[f(e-u)\mid\text{vertex}]`$. For the integral of $`u^2`$ the derivative therefore integrates $`f(2eu-u^2)`$, averaged over the two orientations. For the integral of $`uv`$ the two new conditional means supply the terms involving $`m,m'`$. Renormalization subtracts $`M\mathbb E f`$. Both signs of $`t`$ are allowed, which proves (2).

At every interior prediction $`u`$, up to null sets, each sign leads to a single prediction. To prove this, split a vertex of value $`u`$ into marks $`(u,v_-,v_+)`$ by drawing the two neighbors independently from their conditional laws given the respective signs. Use a dummy value for a missing sign. More precisely, on an original edge $`(u,e,v)`$ set the $`e`$ mark at each endpoint to the other endpoint's prediction. Fill the unused marks at the two endpoints independently from their conditional laws. This is symmetric. At a vertex the pair of marks has the same product law given either incident sign, so the conditional mean sign is still $`u`$. Now
```math
                 m=\tfrac{1-u}2 v_-+\tfrac{1+u}2 v_+.
```
On a plus edge at interior $`u`$ the unused $`v_-`$ varies independently of the other terms of (2), with nonzero coefficient. Its conditional law must be a point mass. The minus edge gives the same conclusion for $`v_+`$. This argument does not require an atom at $`u`$.

For each sign the resulting correspondence is nonincreasing. Otherwise there are two ordered pairs $`u_1<u_2`$, $`v_1<v_2`$ in the support for that sign. Swapping the right endpoints on equal small portions of their neighborhoods, and averaging the change with its transpose, preserves both endpoint marginals by sign and reduces $`\mathbb E uv`$ strictly. This contradicts optimality. The argument works for arbitrary measures by independently sampling the two normalized portions.

## 4. A bound on the length of any monotone chain

Follow the two signs alternately as long as the values are interior. The maps are inverse to themselves on an edge with two interior endpoints, by symmetry and uniqueness. Relations holding almost everywhere can be used along every finite continuation from almost every start, since both signs have positive probability at interior points. Each parity subsequence of values is monotone, because a composition of two nonincreasing maps is nondecreasing. If two successive entries of one parity agree, the path runs on a single pair with both signs giving the same neighbor.

There is a bound, depending only on $`\eta`$, on the length of an interior segment. If there were arbitrarily long ones, take a sequence of segments and choose within each a run of six consecutive values whose two parity ranges both tend to zero. This is possible by dividing into disjoint runs since each parity subsequence has variation at most two. Pass to a subsequence so that their two limits are $`l,h`$ and the sign order is fixed. At each of the central vertices $`m`$ tends to the other parity limit since both neighbors do. Equation (2) on two successive edges gives in the limit
```math
          M=(\eta-4)e(l+h)-(\eta-2)(l^2+h^2)/2+2lh
```
for **both** signs. Thus $`h=-l`$ and $`M=-\eta l^2\le0`$, impossible. This also excludes an endlessly repeated pair.

## 5. Boundary branching and the original colors

At a boundary $`u=\pm1`$ only one sign is possible. The derivative calculation does not exclude different neighbors there. Split that boundary into copies indexed by the adjacent prediction, using the mark construction in Section 3. Keep the original colors on the vertices of the projected edge law. In detail, project the original stationary edge to $`(i,u,e,j,v)`$ with its two displayed colors, replacing each boundary endpoint by the mark of its neighbor. An interior vertex has neighbors determined by the sign, including the mark if the neighbor is a boundary. At a marked boundary the single neighbor is also determined, with the opposite mark if both endpoints are boundaries. Colors are determined from either endpoint and the sign.

Use this symmetric edge measure as the stationary flow of a new Markov chain. The four-word probabilities are unchanged. Given a hidden middle edge, the outer two changes are conditionally independent with probabilities $`(1+u)/2,(1+v)/2`$. This remains true for the new chain because the marks do not change these probabilities.

Now every component of the new chain has bounded size, almost surely. There are at most two neighbors, and a walk that continues by alternating signs must reach a boundary in bounded time, in either direction. Repeated edges with no possible continuation do not increase the bound. To disintegrate over components, order the marked states lexicographically and use the smallest state reachable in that bounded number of steps as a measurable component label. The conditional edge law given the label is symmetric with the same transitions almost surely, since the label is already determined by the first vertex. We have written the four-word distribution as an average of reversible realizations of uniformly bounded size.

The set of word laws achievable with a fixed finite size bound is compact by the closed conditions on stochastic matrices and stationary masses, detailed balance, and the finite choices of letter assignments. Zero-mass states may be dropped. Thus its convex hull is compact, and Carathéodory gives a mixture of at most sixteen such realizations. Their disjoint union proves the result. $`\square`$

The proof only rules out the proposed witness (1). In particular the symmetry that treats both signs alike in the penalty was used when comparing the two limiting derivative equations.
