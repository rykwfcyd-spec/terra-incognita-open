# Passing from stationary moves to a boundary equation

[Statement and classification](TREE-POTENTIAL.md)

Write $`\nu=\nu_x`$, $`\eta=g_*\nu_y`$ on a stationary move, $`R=d\eta/d\nu`$, and normalize each type so its designated vertex is the same root $`o`$ in its own frame. The probability space for an edge with a marked end uses the stationary edge law followed by $`\xi\sim\nu`$. In particular, given the departure type the move does not depend on the mark. All quantities at arrival use the mark in the arrival frame.

## 1. A stationary convexity argument

The arrival type and mark have exactly the same joint law as the departure type and mark. Indeed reverse the edge. At the type now fixed, the mark law is the average of incoming laws transported back along the reversed moves. Harmonicity gives its own law.

Use $`G=G_o^\nu`$ of [the potential calculation](TREE-POTENTIAL.md#2-a-potential-for-one-law) and $`\phi(t)=\sqrt{1+t^2}`$. Replace $`G`$ at each type by $`W=G-a`$, with the unique constant $`a`$ making $`\int\phi'(W)\,d\nu=0`$. This normalization is invariant under changes of frame. Also $`\int|W|\,d\nu\le1+\int |G|\,d\nu`$ by minimality, so $`\phi(W)`$ is integrable within each experiment. In particular $`W`$ is tight under the marked law by tightness of the relative entropies and the typewise bound in Section 2 of the potential calculation.

Let $`W'`$ denote the arrival value at the same end. In the departure frame
```math
              W'-W=\log R - (U_o^\eta-U_o^\nu) + c(x,g,y).          \qquad\text{(1)}
```
All terms are integrable. For $`U_o^\eta`$ use harmonicity and positivity after averaging moves. Now
```math
 \mathbb E[\phi(W')-\phi(W)-\phi'(W)(W'-W)]
                  =-\mathbb E[\phi'(W)\log R] .
```
The potential terms cancel conditionally at departure by linearity and harmonicity, and the last term of (1) cancels by the chosen centering. On the left we used stationarity.

Let $`A(r)`$ be the affine function taking the values $`\pm\log q`$ at $`q^{\pm1}`$. Then $`\mathbb E[\phi'(W)A(R)]=0`$ since $`\mathbb E[R\mid x,\xi]=1`$. The two-valued hypothesis makes the right hand side zero. Under the convergence hypothesis it tends to zero. Indeed $`R`$ is uniformly integrable along the limit since edge reversal gives
```math
           \mathbb E[R\,\mathbf1_{\{R>T\}}]=\Pr\{R<1/T\}.
```
The absolute logarithms are uniformly integrable by assumption. Thus $`\log R-A(R)\to0`$ in $`L^1`$.

Strict convexity gives $`W'=W`$ in the exact case. In the sequence it gives $`W'-W\to0`$ in probability by tightness at both ends. The argument does not need a uniform bound on the means over experiments. In particular it does not need a uniform modulus of continuity of the densities.

## 2. Compactness in the sequence case

Skip to Section 3 for an exact experiment. Only the probabilities and the coordinate changes will be kept in taking a limit. Use weak convergence on the compact end space, and convergence on finite balls for the automorphisms. We give the details because weak convergence of the end laws alone need not preserve two-valued likelihoods.

Write $`f=d\nu/d\omega_o`$. If $`D(\nu\Vert\omega_o)\le H`$, then $`\int f\log_+ f\,d\omega_o\le H+1/e`$. In particular the following bounds hold with constants depending only on $`H,b`$.

* The mass of any cylinder of depth $`j\ge1`$ is $`O(1/j)`$. Indeed the part where $`f\le b^{j/2}`$ has mass $`O(b^{-j/2})`$ there and the entire mass where $`f>b^{j/2}`$ is $`O(1/j)`$.
* Summing the **squares** of the masses at that depth gives $`O(j^{-2}+b^{-j/2})`$. Use the same decomposition, bounding the sum of squares of the high part by the square of its total. Consequently the potential truncated at depth $`m`$ differs from the full potential by $`O(1/m)`$ in $`L^1`$ against any probability of entropy at most $`H`$ in the same frame. Use Cauchy–Schwarz on the two vectors of masses at each depth, followed by summation.

The overlap $`\int\min(1,R)\,d\nu`$ tends in probability over edges to $`1-u=2/(1+q)`$, $`u=(q-1)/(q+1)`$. Indeed $`R`$ differs in mean absolute value from the variable taking $`q`$ on $`\{R\ge1\}`$ and $`1/q`$ elsewhere by $`o(1)`$. Its integral on every edge is one, so the $`\nu`$-mass of $`\{R\ge1\}`$ tends in probability to $`1/(1+q)`$.

On an edge with both native entropies bounded, if $`d(o,go)`$ were large, separating the two centers by a middle edge would bound the overlap by the sum of the two small masses on the wrong sides, by the first cylinder bound. Thus $`d(o,go)`$ is tight. This gives tightness of $`g`$, since automorphisms with bounded root displacement form a compact set by diagonal extraction on finite balls. Both entropies in the departure frame are now tight, as changing the root alters entropy by at most $`l`$ times the displacement. Equation (1) and the bounds above also give tightness of the real edge constant $`c`$.

Extract a subsequential weak limit of $`(\nu_x,g,\nu_y,c)`$, with both end probabilities recorded in their native frames. These are Polish spaces. The limiting probabilities have finite entropy almost surely by tightness and lower semicontinuity, which also follows by taking the supremum of entropies on finite cylinder partitions. The edge law without $`c`$ is reversible. Harmonicity survives by testing continuous functions of the departure probability times cylinder tests of the transported arrival probability. Thus disintegrating at the departure probability gives another stationary reversible walk satisfying harmonicity, now with the native probability itself as type.

Add a mark $`\xi\sim\nu`$, and record $`r=\log R`$ on the same move. Tightness gives a further joint limit. The marginal with the mark but without $`r`$ is still obtained by sampling from $`\nu`$ conditionally on the edge. In the limit $`|r|=\log q`$. The uniform integrated truncation estimate above on sets of bounded entropies passes (1) to
```math
                         r=U_o^\eta(\xi)-U_o^\nu(\xi)-c .
```
In detail, first replace the potentials by their continuous finite truncations, with error small in probability both before and after the limit. Use bounded continuous tests of the residual and send the truncation to infinity. Moreover weighting the mark by $`e^r`$ gives the conditional law $`\eta`$ on each edge, by uniform integrability of $`R`$ and weak convergence against continuous tests of the edge and mark. Since $`r`$ is a function of that edge and mark, $`e^r`$ is the actual derivative and the two laws are equivalent. We obtain the following identity in both the exact and limit cases,
```math
                      G_o^\eta-G_o^\nu=\text{constant}
                        \quad \nu\text{-almost everywhere}.        \qquad\text{(2)}
```
The identity no longer needs $`c`$. No mean entropy assumption on the limiting law is used below.

## 3. What escapes on the tree

Iterate the walk, viewing all the laws $`\nu_i`$ in the frame of time zero. Let $`v_n`$ be the native root at time $`n`$ in that frame. The random measures are martingales, so conditionally on the starting type $`\mathbb E\nu_n=\nu_0`$. For an independent mark from $`\nu_0`$, the log derivative $`\log(d\nu_n/d\nu_0)`$ at the mark is a sum of independent signs times $`\log q`$. Indeed at each step the conditional probability of the positive sign given the mark and all previous moves is $`1/(1+q)`$ by harmonicity and the two values. The null sets cause no problem since each current law is equivalent to $`\nu_0`$. This sum tends to minus infinity. By bounded convergence the mean overlap of $`\nu_n`$ with $`\nu_0`$ tends to zero.

It follows that $`d(o,v_n)\to\infty`$ in probability. Here $`\nu_0`$ may still have zero density on part of the boundary. To see the claim let $`f_0=d\nu_0/d\omega_o`$. On any event of bounded displacement and bounded native entropy at time $`n`$, the densities of $`\nu_n`$ in the original frame have bounded entropy and hence uniformly small mass on sets of sufficiently small $`\omega_o`$-measure. For a small number $`\delta>0`$, the expected mass of $`\{f_0<\delta\}`$ under $`\nu_n`$ is at most $`\delta`$ by the martingale property. On its complement where the final density is at most a fixed large $`J`$, the overlap dominates $`\delta/J`$ times the final mass there. By uniform integrability of the final densities on the given event one can choose $`J`$ so at most $`1/4`$ of their mass lies above $`J`$. Thus the probability of that event has limsup at most $`4\delta`$, and $`\delta`$ is arbitrary. Native entropies are tight by stationarity.

Consequently two conditionally independent marks from $`\nu_n`$ agree up to any prescribed depth in the initial frame with probability tending to one. In fact $`\nu_n`$ gives mass near one to the depth-$`m`$ cylinder through $`v_n`$, since its complement is viewed from $`v_n`$ through a cylinder whose depth tends to infinity. Use the first cylinder bound on sets of bounded native entropy.

These facts imply two conclusions.

**Constancy.** Draw those two marks. Their initial $`G_o^{\nu_0}`$ values differ by a quantity tending to zero in probability. To prove it, truncate $`G`$ on the initial probability space and approximate in probability by a function of the initial type and finitely many initial edges of a mark. Both marks separately have the original law with the initial type, and agree on those edges with high probability. By (2) and the change-of-root formula, the difference equals the difference of the two native $`G`$ values at time $`n`$ exactly. The distribution of the latter pair is independent of $`n`$. Thus $`G`$ is constant almost everywhere for each law, up to a null set of types.

**Positivity.** Let $`S=\{f_0>0\}`$. It is also the positive-density set at time $`n`$ up to visual null sets. We show $`\omega_{v_n}(S^c)\to0`$ in probability. Take one mark $`\xi\sim\nu_n`$. It has conditional marginal $`\nu_0`$ given the initial type. For any fixed $`J`$, except for a probability small when $`J`$ is large, the ray to $`\xi`$ follows the path to $`v_n`$ until within $`J`$ edges of $`v_n`$. This uses the first cylinder bound from that vertex for a ray that would backtrack more than $`J`$ edges. Write $`z`$ for the vertex at depth $`d(o,v_n)-J`$ along the common segment, discarding the event that the depth is negative. Then $`\omega_{v_n}\le b^J\omega_z`$. As $`z`$ goes to infinity along the ray to an initial mark, $`\omega_z(S^c)`$ tends to zero. Indeed ordinary cylinder differentiation for $`\omega_o`$ gives relative mass tending to zero along that ray for $`\nu_0`$-almost every mark. From $`z`$ discard the directions going at least $`h`$ levels back, of mass $`O_b(b^{-h})`$. On the rest $`\omega_z`$ is bounded by $`O_b(b^h)`$ times the original conditional uniform law in the cylinder $`h`$ levels back. First fix $`h`$, then let $`h`$ grow. Almost sure convergence along the ray gives convergence in probability also at these random depths tending to infinity, without independence. This proves the assertion by fixing $`J`$ first and finally making its exceptional probability arbitrarily small. But the law of $`\omega_{v_n}(S^c)`$ is stationary, so it is zero almost surely.

Together these conclusions prove [equation (1) of the classification](TREE-POTENTIAL.md#3-the-equation-forced-by-a-stationary-walk). Sections 3 and 4 there finish the proof of the exact theorem and of $`q=b`$ in every subsequential limit.

## 4. Choosing the projected vertices before taking a limit

Choose any median of the native measure, breaking ties by an enumeration. Its distance from the native root is tight by the cylinder bound. Record both chosen vertices in the compactness argument. The median inequalities pass to the limit since the sides of every edge are clopen. A vertex view has a unique median, its own vertex. Consequently the chosen vertices across a typical edge must be neighbors with probability tending to one. After rerooting at the chosen vertex by fixed automorphisms, the native measure converges weakly in probability to the uniform view. This means convergence of all fixed-depth cylinder probabilities. If the native densities in the original root frame lie with probability at least $`1-\epsilon`$ in an $`L^1`$ compact set depending just on $`\epsilon`$, then the same is true in the chosen median frames by tightness of the displacement. On these sets weak convergence of the measures to the uniform law forces convergence of the densities in $`L^1`$. This proves the stated total variation conclusion. $`\square`$
