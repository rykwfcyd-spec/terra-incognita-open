# The binary obstruction survives finite precision

[Extremum](INFINITE.md) · [Exact paths](COUNTABLE.md)

## 1. Results

Fix a sufficiently small **constant** $`\delta>0`$ in [the binary extremum](INFINITE.md#1-result-and-a-short-observable-criterion). Fix any maximizing law $`p`$ of the four readings. Give candidates TV tolerance $`e`$ in the observed word distribution and budget $`s`$ for the relative entropy of the stationary internal edge against its reverse. Write $`\epsilon=e+s\downarrow0`$. At least one allowance is positive.

**Theorem.**

- The least possible number of internal states is of order $`\log(1/\epsilon)`$.
- The least possible stationary Shannon entropy of discrete devices stays bounded.
- Every candidate has essential worst-start mixing time at least $`c\log(1/\epsilon)`$, with no dimension restriction.

The first two upper bounds hold simultaneously, even using just one of the allowances. The mixing conclusion here is a lower bound. It does not assume that a truncated path mixes, which can fail on a bipartite path.

For the upper bounds take a finite mixture of paths realizing $`p`$ as in [the countability theorem](COUNTABLE.md#5-geometric-tails-and-maximal-worst-start-distance). Retain a segment of $`C\log(1/\epsilon)`$ edges on each path, with their original weights and end vertices of degree one. Normalize within each component. Removing tails and changing transitions at the two endpoints costs exponentially little in the segment length, by the geometric tails. More explicitly the vertex masses are proportional to the adjacent edge sums. Their TV change is bounded by a constant times the omitted edge mass. Up to the first visit to an endpoint the transitions agree, and in a word of fixed length the probability of any such visit from stationarity is at most the word length times the stationary endpoint mass. Both bounds are exponentially small. The normalized entropy stays bounded by summing the geometric envelopes. If $`s`$ is larger than $`e`$, use sufficiently accurate truncation and [exact correction](REPAIR.md#3-exact-correction-by-short-visits-to-a-finite-register). This adds boundedly many states and bounded entropy. Otherwise use $`e`$ alone.

For the lower bounds it suffices to treat reversible chains with score in (1) of the extremum at least $`M_\delta-\eta`$, for small $`\eta>0`$. The score is a bounded linear statistic, and [the return to reversibility](REPAIR.md#2-making-a-chain-reversible-without-leaving-a-slow-exceptional-set) keeps the states and increases mixing time by at most a universal factor. Its observation error is $`O(\epsilon)`$. Thus we can take $`\eta=C\epsilon`$. Throughout, constants may depend on the fixed $`\delta`$.

## 2. Near optimizers have almost single-valued transitions

Keep the scaled prediction $`u=(2x-1)/\gamma_i`$ and write $`J`$ for the stationary symmetric flow on colored predictions. A source is in the interior region if $`|u|\le9/10`$, so both incident probabilities are bounded below. The following estimates also hold on any fixed compact interior region, changing constants.

**Splitting estimate.** At a source with a specified kind of edge let $`V`$ denote the destination prediction on that kind, and let $`\bar V`$ be its conditional mean there. Then
```math
         \int_{\text{interior, specified kind}} (V-\bar V)^2\,dJ
                                                   \le C\eta .    \qquad\text{(1)}
```
It suffices to prove this for a possibly marked symmetric flow, keeping all marks in the conditioning. Duplicate the vertices into left and right copies with directed left-to-right edge distribution $`J`$ and the reverse in the opposite direction, each of stationary weight $`1/2`$. This preserves the score. Split the left vertices by the sampled neighbor mark $`V`$ of the specified kind as in [the extremal variation](INFINITE.md#3-what-a-finite-optimizer-would-look-like). That incident edge uses its actual destination as the mark. On an edge of the other kind draw the mark independently from the conditional distribution of $`V`$ at the source.

On the other kind only, for these left sources, multiply edge mass (and its reverse) by $`1+t b (V-\bar V)`$, with $`b`$ a sign chosen below and $`t`$ a small constant. Total mass and right incidences are unchanged since the mark is centered even conditional on that edge. The left prediction changes by recomputing the conditional color probabilities. Formula (4) there applies. In the derivative, terms independent of the mark integrate to zero. The coefficient of $`V`$ in the left contribution is $`-8(k-x)p/\gamma_i`$, where $`k`$ is the change indicator on the varied edge and $`p`$ is the original probability of the marked kind. Both $`|k-x|`$ and $`p`$ are bounded below, and the sign is constant. Choosing $`b`$ accordingly gives a gain at least $`ct`$ times the left integral of the conditional variance. The second-order error is bounded by $`Ct^2`$ times the same integral. Indeed the left mass factor is $`1+t(1-p)b(V-\bar V)`$, and the new change probability is the original numerator plus $`tk(1-p)b(V-\bar V)`$ divided by that factor. Right predictions stay fixed. The score uses bounded quadratic terms in the left prediction and a product with the right one. Taylor's formula for these expressions with denominator at least $`1/2`$ gives the stated remainder also after summing over all incident edges. Since the gain cannot exceed $`\eta`$, this proves (1).

**Two-edge estimate.** Take two independent edges $`(i,u;j,v),(i',u';j',v')`$ from $`J`$. On the event $`E`$ of identical ordered colors and two interior sources,
```math
 \int_E 1_{\{|v-v'|>L|u-u'|\}}\,|v-v'|^2\,d(J\otimes J)
                                                    \le C\eta    \qquad\text{(2)}
```
for a sufficiently large constant $`L`$.

To see this use the same two-sided representation before splitting. On the indicated event, exchange the two right ends with probability $`1/2`$, using the resulting first edge for the new left-to-right law. Symmetry of the selection in the sampled pair preserves right and left incidences by color, and therefore all predictions. The change in score has absolute value at most $`C\int |u-u'||v-v'|`$ on that event, by expanding the sum of the two edge products. The new gap to the maximum is at most $`\eta+(C/L)\int|v-v'|^2`$ on using the same restricted integral. Conditional on the original pair, the new destination has variance $`|v-v'|^2/4`$ on the event. Averaging over the pair gives a lower bound for its new conditional variance given just the left source and edge type. Apply (1) to the modified flow, summing over types. Take $`L`$ large enough to absorb the last term, proving (2).

### One good set for two different chains

Reorder all three edge couplings of $`J`$ in opposite rank order, preserving their marginals by color, as in [the rank construction](COUNTABLE.md#2-three-choices-of-coupling). Call the new projected flow $`J'`$. This can only increase the score since it decreases the product integrals. In particular the average $`(J+J')/2`$ is also feasible with gap at most $`\eta`$. Apply (2) to this average. It gives the following useful consequence.

Delete a set of directed edges, symmetric under reversal, of mass at most $`C\eta^{1/8}`$ for **each** flow. On any two remaining edges from either flow, with matching ordered colors and $`|u|,|u'|\le 0.87`$, we have
```math
                      |v-v'|\le L|u-u'|+C\eta^{1/8}.              \qquad\text{(3)}
```
Indeed bin both endpoints in intervals of width $`\eta^{1/8}`$, keeping colors. Delete rectangles with mass less than $`\eta^{3/8}`$ in the average. There are $`O(\eta^{-1/4})`$ rectangles, and the deletion is symmetric. If a pair of remaining edges violated (3) with a large enough constant, the entire pair of rectangles would contribute in (2), with differences in $`v`$ exceeding a large constant times $`\eta^{1/8}`$. The product mass is at least $`\eta^{3/4}`$, giving a contradiction. We call the remaining edges good. This argument controls the actual chain as well as the ordering used to find paths.

## 3. Long ordered segments of visible weight

Use the directed path decomposition of the ranked chain with flow $`J'`$. We recall details needed also when predictions have ties. The rank at each color is split continuously before transporting. On interior points the maps are invertible on ranks. The four-step map is increasing on the same role. Along a cycle ranks repeat at stride four. On a path with a left end, comparisons four places apart start in increasing order because the leftmost prediction has the smallest possible $`z`$ for its role, while the point four steps later is either interior or terminal. Using ranks ordered in the direction of $`z`$ preserves this weak order throughout the path. With only a right end work backwards. On a bi-infinite path, ranks on stride four move in one direction, and if $`z`$ were nonincreasing, the ratios of weights along a stride would be nondecreasing, precluding summability as in [the exact case](COUNTABLE.md#5-geometric-tails-and-maximal-worst-start-distance). Consequently
```math
                    z_{j+4}\ge z_j
```
in every case, now allowing ties. On either orientation of a path or cycle write $`w_j`$ for its directed weights normalized to sum one. Its gap $`g=M_\delta-\sum w_j R_j`$ is nonnegative. Using the components with their actual stationary weights and splitting opposite directed orbits when distinct gives $`J'`$ on sampling a directed edge. Thus the average of $`g`$ is at most $`\eta`$.

### The cost of crossing $`4/5`$

There is a $`\delta_0>0`$ such that for $`0<\delta<\delta_0`$, any crossing $`z_{j-1}<4/5\le z_j`$ on such an ordered path satisfies
```math
                             g>\delta^3 w_{j-1}.                 \qquad\text{(4)}
```
This applies also to an infinite suffix. A cycle cannot have a crossing under the small-gap assumption in (4) for small $`\delta`$, by the fixed four-period loss in [Section 4](INFINITE.md#4-the-path-coordinates-and-the-value-near-the-center).

Here are details to make explicit the uniformity of the finite-path argument. Otherwise take $`\delta\downarrow0`$ with $`g\le\delta^3 w_{j-1}`$. In the suffix comparison of [Sections 5–7](INFINITE.md#5-a-tail-cannot-be-paid-for-far-from-its-first-edge), the inequality against any continuation can now lose at most $`g/w_n`$ per unit of starting weight. This follows by replacing the suffix, since the original whole adjusted reward is $`-g`$ and the new one is nonpositive. At $`n=j-1`$ the loss is at most $`\delta^3`$. The bound $`W_{j-1}\le C w_{j-1}`$ holds by the same summation and concentration argument. For infinite sums the final boundary term tends to zero because the weights are summable. Comparison with a jump to $`4/5`$ and a constant continuation gives $`z_j\to4/5`$. Hence $`w_j/w_{j-1}`$ has a positive lower bound by (5) of that proof. For every fixed number of subsequent edges, (9) there holds inductively, since the weight ratios stay bounded below, and $`g/w_n=O(\delta^3)`$ with a constant allowed to depend on that fixed number. To obtain (10) there, for each fixed comparison length the extra loss divided by $`\delta^2`$ tends to zero. The bound for a remaining tail only uses the upper bound on the adjusted reward and (8) there, which still has the same uniform constant when $`g/w_n\le1`$. Thus (11) there again contradicts the ordering. This proves (4).

In particular any exact optimizing path has $`|z|\le4/5`$ on its whole support. It has a vertex of small absolute $`z`$ by the center estimate. Apply (4) in either orientation, noting that reversing changes the sign of $`z`$. In fact on a bi-infinite path each stride is strictly increasing. A threshold exceeded earlier on a stride would also be exceeded later, so the same crossing argument applies. The projected support, including limits, is therefore in the stated closed interval. Reduce $`\delta_0`$ when necessary.

### Selecting starting vertices without assuming uniqueness of the optimizer

We argue along an arbitrary sequence $`\eta\downarrow0`$ and take a subsequence on which the projected vertex measures converge weakly to $`\mu`$. By compactness any limit of the edge measures is maximizing with vertex law $`\mu`$. The limiting edge relations are unique on the interior for each edge kind, and the same for any two maximizing flows on $`\mu`$, by applying uniqueness to their average. Thus fixed finite alternating paths in $`J'`$ converge in distribution to the corresponding ones in this maximizing law. More precisely sample a directed edge, continue by alternating, and use a cemetery mark at a finite end. For a fixed length the distribution of each visited directed edge, until leaving $`|u|<0.85`$, is bounded by a constant times $`J'`$, using the bounded ratios (5) there. The limiting law gives zero mass outside $`|u|\le4/5`$, so the chance of leaving in those steps tends to zero. Any subsequential limit has the prescribed deterministic edges conditional on the initial role and vertex. This proves the convergence claim.

For each role $`r`$ (the color and the outgoing kind) let $`t_r`$ be the top of the support of $`z`$ in that role under $`\mu`$. The role distribution and the corresponding color distribution are equivalent with bounded density ratios because both probabilities are bounded below. The four monotone maps along successive roles are nonsingular in both directions with bounded density ratios by the same incidence bounds. No top endpoint has an atom. If it did, monotonicity and the inverse maps would send it to the top atom in the next role, returning after four steps and producing a finite component, contrary to [the exact result](COUNTABLE.md#4-a-forced-path-for-every-maximizer).

Choose numbers $`b_r<b'_r<t_r`$ above $`-0.84`$ so near the tops that the union $`U`$ of the corresponding colored regions $`z>b_r`$ over **all four roles** has $`\mu`$ mass less than $`1/16`$. Use continuity points. Every role has nontrivial spread by the absence of a top atom. An initial directed edge sufficiently high in one role has a fixed positive chance in the limiting law of having its first four vertices satisfy $`z_k>b'_{r_k}`$ for $`k=0,1,2,3`$. Indeed the inverse images of these upper portions are upper portions of positive measure by order and nonsingularity. Moreover $`z_4>z_0`$ almost surely by the strict order on the exact paths. For some $`\kappa>0`$ the event still has positive probability if we impose $`z_4-z_0>\kappa`$ and $`z_0<4/5`$. The latter holds almost surely. By the fixed-length convergence this event has probability bounded below also along the subsequence for small $`\eta`$.

There are at most $`16/\kappa`$ possible starting indices for this event in any one ordered path, by summing the stride differences in the four residue classes and using $`|z|\le2`$. Thus a fixed positive share of this event has normalized initial weight $`w_0\ge c_0>0`$ after reindexing at the selected edge. We can also require
```math
                  g\le \eta^{1/2},
       \qquad \sum_{\text{bad edges on path}}w_j\le \eta^{1/16}. \qquad\text{(5)}
```
Indeed the failure probabilities tend to zero by the average gap and the deleted mass bound. These choices are simultaneous, using the same ordered path and one starting index. A cycle cannot satisfy the strict stride condition.

### Propagation

There is an absolute $`a>0`$ small enough such that, for $`m=\lfloor a\log(1/\eta)\rfloor`$, the selected path continues through at least $`2m+5`$ further edges, all good, with
```math
      b'_{r_j}\lt z_j<4/5,\qquad
                     w_j\ge c_0 B^{-j}>\eta^{1/16}.              \qquad\text{(6)}
```
Here $`B`$ is a fixed bound for both weight ratios in the region $`-0.84<z<4/5`$. The lower thresholds follow by stride ordering. At a possible first crossing, or terminal point, (4) contradicts (5) as long as the preceding weight is above $`\eta^{1/16}`$. Otherwise the next weight is at least $`1/B`$ times the preceding weight. This gives (6) by induction, as $`a`$ can be taken with $`2a\log B<1/16`$. The weighted bad-edge bound then ensures goodness.

## 4. Counting and mixing lower bounds

Compare successive pairs of edges four indices apart, in the **backward** direction. The physical predictions $`u`$ have equal coordinate signs at corresponding roles. Estimate (3) therefore gives
```math
             z_{j+4}-z_j\le L(z_{j+5}-z_{j+1})+C\eta^{1/8}.
```
Since the first difference exceeds $`\kappa`$, all the differences through $`2m`$ are strictly positive if $`a`$ is small enough that $`(2+L)^{2m+5}\eta^{1/8}\to0`$. In particular the ordered path contains at least $`c m`$ different predictions at one fixed color. Reordering preserved the prediction distribution. For a finite candidate there cannot be more distinct predictions than internal states, proving the count lower bound. Here the chosen path is sampled on the full-measure set using only values in the support of that distribution.

To prove the mixing bound, return to the **actual** chain with flow $`J`$. Give vertex $`m`$ of the selected path a coarser bin, by color and prediction, of width $`\eta^{1/32}`$. We can require its stationary mass to be at least $`\eta^{1/16}`$. In fact the union of all lighter coarse bins has stationary mass $`O(\eta^{1/32})`$. Among the starting edges of the positive-probability event above, shifting forward $`m`$ places multiplies the probability bound for this union by at most $`B^m`$ by (6). The shift is injective on directed paths. Choose $`a`$ also with $`a\log B<1/32`$. This excludes a vanishing fraction and justifies the selection without assuming the chosen path has positive mixture mass.

Condition the actual stationary chain on starting in this coarse bin. The probability of any bad edge in the next $`m`$ steps is at most $`C m\eta^{1/8-1/16}=o(1)`$ by stationarity before conditioning. On good edges its prediction follows a walk on the selected segment starting at index $`m`$, moving one position in either direction according to the next observed color. The two incident kinds there are different. By (3) the absolute error after $`k`$ such steps is at most
```math
                       (L+2)^k(\eta^{1/32}+C\eta^{1/8}).
```
Choose $`a`$ with $`a\log(L+2)<1/32`$. Then the error is $`o(1)`$ up to $`m`$ steps, and the interior condition in (3) holds inductively by (6). The final colored prediction thus belongs to $`U`$ with probability $`1-o(1)`$, since the four fixed gaps $`b'_r-b_r`$ are positive. The stationary mass of $`U`$ is below $`1/8`$ for small $`\eta`$ by construction and weak convergence. The essential worst-start mixing distance at lag $`m`$ therefore exceeds $`1/4`$.

All restrictions on $`a`$ involve only fixed bounds in the proof. The starting masses and the thresholds could depend on the chosen limit. If either logarithmic lower bound failed, take a violating sequence first and extract the subsequence used in Section 3 to get the contradiction. This proves the theorem. $`\square`$

### What the argument uses

The ordering gives a long segment within a small part of the stationary distribution. Replacing transitions by their ordered couplings can change mixing drastically. The estimate (3), obtained by splitting the sources after a partial exchange of destinations, makes that same segment useful for the original transitions. The result is a lower bound in worst-start TV. It is consistent with bounded stationary entropy and does not give a logarithmic lower bound on mutual information.
