# Cycles forced inside two consecutive levels

[The two values](CONVERSE.md) · [The space of heights](../spectral-interval/DIRECTIONS.md)

## 1. Results

Take the simple walk on a $`d`$-regular Cayley graph. Assume its full Poisson boundary has the two likelihood ratios $`q,1/q`$ on steps, with $`q>1`$. At a typical direction $`\xi`$ let
```math
           H_\xi(g)=\log_q(dg_*\nu/d\nu)(\xi),\qquad
           p=1/(q+1),\qquad k=dp,\qquad m=d-k .
```
Each vertex has $`k`$ edges up and $`m`$ down, and the heights change by one.

Suppose $`k\ge2`$. For almost every $`\xi`$, simultaneously between **every** two consecutive heights, keep just the edges between those levels. This gives a graph of degrees $`k`$ below and $`m`$ above. Then the following hold.

- Every finite nonbacktracking path of positive length in this graph extends to a cyclically nonbacktracking closed walk in the same two levels.
- To turn this graph into a forest by any measurable rule consistent under moving the root, one has to delete at least $`k-1-1/q`$ edges on average per lower vertex. The reference law at a lower vertex is $`\nu`$, with the lower height normalized to zero. Independent invariant labels are allowed.
- When $`d=5,k=2`$, a lower vertex lies on a simple cycle in the two levels with probability at least $`1/3`$. Even a pair of upward edges that does not lie on a common simple cycle must, almost surely, lie consecutively on a closed walk as in the first statement.

With two independent directions, keep instead the edges where they disagree. At the original root the expected degree is $`2km/d`$. Every such forest selection requires at least $`km/d-1`$ deletions per vertex, counting each undirected edge once on average. This bound is $`1/5`$ in the five-generator case.

## 2. Probabilities on the group that move with the root

We include the short argument we need from boundary amenability. Compare [Kaimanovich, Amenability and the Liouville property](https://arxiv.org/abs/math/0402352) and the theory of costs and treeings in [Gaboriau's lectures](https://perso.ens-lyon.fr/gaboriau/Travaux-Publi/ME-Cost-L2-Lectures/ME-Cost-L2-lectures.pdf). We use graphs on the group itself so that no freeness assumption on the boundary action is needed.

Write $`X_n`$ for the walk, $`S`$ for its first step and $`Z`$ for its boundary point. Let $`a_n^\xi`$ be the conditional law of $`X_n`$ given $`Z=\xi`$. Then
```math
 \int\|a_n^\xi-s a_{n-1}^{s^{-1}\xi}\|_1\,d\nu(\xi)\to0
                               \qquad(s\text{ a generator}),\qquad\text{(1)}
```
where $`s`$ on a probability denotes left translation. Indeed $`I(S;X_n)=H(X_n)-H(X_{n-1})\downarrow h`$. Given $`X_n`$ the later boundary point is independent of $`S`$, and $`I(S;Z)=h`$ by the [Poisson entropy identity](CONVERSE.md#2-a-proof-just-by-counting-signs). Hence $`I(S;X_n\mid Z)\to0`$. This is an average of divergences between the conditional laws with and without the specified first step. The conditional step weights are $`\mu(s)q^{H_\xi(s)}`$, bounded below on each supported step. Conditional on both the step and the direction the endpoint law is exactly the translate in (1), proving the limit by Pinsker's inequality.

Use the Cesàro averages $`b_n^\xi`$ of $`a_i^\xi`$ for $`1\le i\le n`$. By shifting the index in (1) we get
```math
 \int\|b_n^\xi-g b_n^{g^{-1}\xi}\|_1\,d\nu(\xi)\to0\qquad\text{(2)}
```
for every fixed $`g`$. For a word telescope over letters, using bounded change of measure for each fixed translate. This also holds if independent labels or other independent directions are present and we use only the first direction in the definition of $`b_n`$.

## 3. A forest bound

We give the argument for the following situation. A random root observation specifies a graph on $`G`$ with a fixed finite list of possible edge displacements. Rerooting at a neighbor $`g`$ translates the graph by $`g^{-1}`$ and the data accordingly. For fixed $`g`$ this rerooting on the event of a retained edge to $`g`$ preserves the observation measure onto the reverse event. The probabilities of (2) transform with vanishing integrated error on these events. One may use a finite measure instead of a probability.

For every equivariant measurable forest of retained edges the integrated degree of the root in the forest is at most twice the total mass. Indeed given a target vertex $`y\in G`$, orient each tree toward its vertex closest to $`y`$ in word distance, breaking ties by a fixed enumeration of $`y^{-1}G`$ (compare the relative elements $`y^{-1}z`$ of the candidates $`z`$). This rule commutes with simultaneous translation. Outdegree is at most one, and each edge is oriented once. At the root average the orientations over targets of law $`b_n^\xi`$. On reversing an edge by rerooting, that distribution in the old coordinates changes by the error in (2). Hence integrated indegree and outdegree differ by $`o(1)`$, after summing over the finite list. The claim follows. It holds also after restricting the measure to any invariant event of components.

The same edge reversal gives the mass transport identity for nonnegative assignments of mass from a vertex to vertices in its component. In fact for displacements reachable by any fixed path label the change of root is a composition of measure-preserving partial bijections. For each group displacement partition the event of connection according to the first witnessing path in an enumeration. The images are disjoint by invertibility of rerooting for that displacement. Sum the resulting change-of-variable identities over displacements. Alternatively in the two applications below the endpoint change of density is explicit.

## 4. The two levels

Take root data $`(\xi,i)`$ with $`i=0,1`$ and masses $`q^{-i}\nu(d\xi)`$. The levels of the selected graph are $`-i,1-i`$, so the root is at the lower level for $`i=0`$. On an edge to $`s`$ of height change $`a=H_\xi(s)`$, change the data to $`(s^{-1}\xi,i+a)`$. The density change from pushing $`\nu`$ forward is $`q^{-a}`$ at the new point because $`H_{s^{-1}\xi}(s^{-1})=-a`$. Hence the weights agree exactly on reversal. The forest bound applies, since (2) is unaffected by these two fixed weights.

The integrated degree is $`k+m/q=2k`$ and the total mass is $`1+1/q`$. The integrated degree lost is at least $`2(k-1-1/q)`$. Equal amounts are lost at the two ends by edge reversal. This proves the deletion claim.

Give the edges independent continuous labels and delete every edge which is largest on some simple cycle. The remainder is a forest. At any vertex its incident edge of least label cannot be deleted as a largest edge. At $`k=2`$ at most one incident edge is therefore lost at a lower vertex and any loss witnesses a simple cycle there. For $`m=3`$ the probability is at least $`2-1-2/3=1/3`$.

No component seen from the root can be a tree with positive probability. Restricting to this event, the two sides still have masses in ratio $`1:1/q`$ by edge reversal of the full degrees. Its mean degree would be $`2k/(1+1/q)>2`$, contrary to Section 3. In fact almost surely every component contains a cycle, using equivalence under translations and countability, also allowing all integer levels.

In a component containing a cycle, let the core be the union of all its simple cycles and all simple paths connecting them. A tree attached to the core can meet it at only one vertex. More explicitly, the core is connected, and a component of its complement cannot contain a cycle or have two attachments, since these would put more vertices in the core. Any such attached tree must be infinite by the minimum degree of two. Send one unit of mass from each vertex outside the core to its unique attachment. Outgoing mass is bounded and incoming mass can only be zero or infinite. The identity in Section 3 rules out positive probability of being off the core. By countability again, no such tree occurs almost surely. In particular each side of a bridge contains a cycle.

For any oriented edge, after deleting that edge the component of its head still contains a cycle. The bridge case was just proved. In the other case the only possible failure would be a component with just one simple cycle and no attached trees, contrary to the upper degree $`m>2`$. Given a nonbacktracking finite path, at its terminal vertex take a shortest access path to a cycle avoiding the final edge in this deleted graph. Traverse the cycle and retrace the access path. Now take the original path backwards. At its other endpoint do the same using deletion of the initial edge. This closes the walk with no consecutive inverse steps even at the join. At a degree-two lower vertex use the two-edge path through both incident edges. This proves the extension claim.

## 5. Two directions and horizontal moves

On two independent directions, traversing any disagreement edge changes the two densities by reciprocal factors. The integrated degree is $`d\cdot2p(1-p)`$. Section 3 now gives the stated deletion bound on disagreement edges.

For a further restriction, let $`g_1,\ldots,g_j`$ freely generate a free subgroup with this basis. Keep a move between $`x`$ and $`xg_i`$ only when the height does not change. These moves form a forest, and rerooting on each is measure preserving by the same density rule. Consequently
```math
                     \sum_{i=1}^j \Pr_\nu\{H_\xi(g_i)=0\}\le1 .
```
For instance at $`q=3/2`$ write $`A_s=\{H_\xi(s)=1\}`$. For $`g=s^{-1}t`$ the probability in this sum is
```math
          1-(q+q^{-1})\big(p-\nu(A_s\cap A_t)\big).
```
Indeed the signs at $`s,t`$ must agree and the direction as viewed from $`s`$ has weight $`q^{H_\xi(s)}`$ under the change of variables to that viewpoint. Equivalently integrate $`\mathbf1_{\{H(s)=H(t)\}}`$ against $`s_*\nu`$. Thus no three such words with overlaps at least $`1/10`$ can freely generate, since each contributes at least $`7/20`$.

The argument used maximal boundary information through (1). Merely assigning the correct local signs with a stationary distribution would be insufficient. An oriented regular tree admits two upper and three lower edges at every vertex with no cycles anywhere, and the entropy read from the orientation falls short of the endpoint entropy. The restrictions here do not decide whether the two-to-three case exists on another group. $`\square`$
