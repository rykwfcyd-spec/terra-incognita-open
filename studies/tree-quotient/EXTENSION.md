# Every finite reciprocal sign path extends to a group action

[The six-step obstruction](SIX.md) · [Five generators](TWO-PEAKS.md)

## 1. The statement

Fix rational $`q>1`$, $`p=1/(q+1)`$. Take **any** finite path of probability measures $`\lambda_0,\ldots,\lambda_n`$ as in [the finite path problem](SIX.md#1-the-finite-question), with this $`q`$ and $`n\ge1`$. Thus every successive likelihood ratio takes the two values $`q,q^{-1}`$, and relative entropy is symmetric for every pair of times. Take only the joint sign distribution, which loses none of these conditions.

There is a group with a finite symmetric generating set and a stationary probability $`\nu`$ for the simple walk on a compact group space such that

- every step likelihood ratio is $`q`$ or $`1/q`$ almost surely,
- $`D(x_*\nu\Vert y_*\nu)=D(y_*\nu\Vert x_*\nu)`$ for **all** group elements $`x,y`$,
- along a specified path of length $`n`$ the joint sign distributions viewed from every point of the path are exactly the given ones.

One can take any integer degree $`d`$ with $`k=dp`$ integral and $`k\ge2n`$. For $`q=3/2`$ and $`n=6`$ this gives degree 30. The observation constructed here fails to be determined at infinity by the walk. This qualification is essential.

## 2. Splitting the tree into paths

Use the free product of $`n`$ infinite cyclic groups with positive generators $`a_1,\ldots,a_n`$ and $`D=d-2n`$ copies of $`C_2`$ with their standard generators. Declare the paths labeled $`a_1\cdots a_n`$, one from every starting vertex, to be the active blocks. Each undirected edge labeled by a cyclic generator belongs to exactly one of these blocks, since its positive direction and its position in the word determine its start. Each remaining edge is a separate one-edge block, called auxiliary.

More generally the proof also allows a single infinite cyclic generator and its full lines as the active blocks. In that case replace $`2n`$ in the count of incident active edges by 2, and replace the finite list of laws by a shift-compatible family along a whole line. The construction on lines is used in [the degree-five example](TWO-PEAKS.md). In both cases the observation on an active block is the whole sign assignment on its edges. A positive sign means increasing in the specified direction. The opposite orientation of an edge always gets the opposite sign.

The incidence graph of the blocks and the vertices they contain is a tree. Indeed each block is a connected subtree, the blocks partition the edges, and a simple incidence cycle would give a closed walk in the Cayley tree using no edge twice. Connectivity is immediate. Every vertex has the same incident positions in the block types. In the finite case one active block passes through it at each time $`i=0,\ldots,n`$.

## 3. The joint rule at one vertex

At a vertex $`x`$, independently choose the active block sign assignments incident to it with their laws **viewed from $`x`$**, hence $`\lambda_i`$ at position $`i`$. Each outgoing active edge has positive sign with probability $`p`$, since the adjacent law is normalized. For a reversed edge this follows from reversing the likelihood ratio.

If $`A`$ outgoing active edges were positive, choose a uniform subset of size $`k-A`$ of the $`D`$ auxiliary edges to be positive from $`x`$. This is possible because the number of incident active edges is at most $`k`$, and $`d-k\ge k`$. An individual auxiliary edge has positive probability $`p`$ after averaging. Call this joint vertex rule $`J_x`$. On an auxiliary block the two endpoint laws of its sign thus differ by a factor $`q`$ if positive from the first endpoint and $`1/q`$ otherwise.

To sample the law $`\nu_x`$ of the whole tree, start with $`J_x`$. From each assigned block extend at each of its other vertices $`z`$ by $`J_z`$ conditional on that assigned block value. Continue independently into the resulting branches. This is a countable construction on the incidence tree, and agrees on overlapping data by design. All laws on the same block are equivalent. For the infinite-line version the distributions in use have countable support and the same construction works simultaneously at countably many vertices. The ambient compact space can be the product of the edge sign sets, with the left translation action.

If $`x,y`$ lie on a common block, the conditional laws off that block given its assignment coincide for $`\nu_x,\nu_y`$. The change of measure is exactly the ratio of the two block marginals. In particular for neighbors it is $`q`$ or $`1/q`$ according to the sign. The construction is equivariant under translations, so $`\nu_x=x_*\nu_1`$. There are exactly $`k`$ positive edges at each vertex, hence $`\sum_s\mu(s)\nu_{xs}=\nu_x`$ by $`pq+(1-p)/q=1`$. Restriction to any one active block recovers the required laws.

## 4. Reciprocity survives passage between blocks

Call an indicator of a positive sign on an edge out of $`x`$ native at $`x`$. For two edges $`e,b`$ and any choice of one endpoint $`x`$ of $`e`$ and one endpoint $`y`$ of $`b`$, we will prove
```math
            \mathrm{Cov}_{\nu_x}(\mathbf1_e,\mathbf1_b)
                =\mathrm{Cov}_{\nu_y}(\mathbf1_e,\mathbf1_b).\qquad\text{(1)}
```
The choice of orientation complements an indicator if changed. Inside a single block this follows from its assumed reciprocity by [the bilinear calculation](SIX.md#2-linear-constraints). Indeed the signed measure difference on an edge equals $`q-q^{-1}`$ times the centered native indicator times its native law. Reversing an edge changes both signs and allows either native endpoint.

The following property of $`J_z`$ is crucial. The conditional mean of any bounded function of a **different** incident block, given a particular incident block $`C`$, is a constant plus a linear combination of the indicators on $`C`$ native at $`z`$.

- For auxiliary $`C`$ this follows because its observation is binary.
- Two different active blocks are independent at $`z`$.
- Given an active $`C`$, the conditional probability that a specified auxiliary edge is positive is $`(k-\mathbb E[A\mid C])/D`$. All other active blocks are independent of $`C`$.

Take the unique chain of blocks from the block of $`e`$ to that of $`b`$. At each intermediate change of block use the common vertex as the next observation point, starting at $`x`$ and ending at $`y`$. Compare the laws at the entry and exit vertices of one block $`C`$ in this chain. If these vertices coincide there is nothing to prove. Given $`C`$, the observations on the two sides of the chain are conditionally independent, with the same conditional laws for either root choice. At a terminal block one of the observations is determined by $`C`$ itself. The two conditional expectations are affine in native indicators of $`C`$ at the entry and exit respectively. Indeed first average the outside branch conditional on its incident block and then apply the property of $`J_z`$ above. In the terminal case the observation itself is a native indicator up to complementation.

The covariance is therefore the covariance of the two conditional means under the law on $`C`$. By (1) within $`C`$ and bilinearity this is identical at entry and exit. Telescoping proves (1) globally. Pairing the measure and log differences on every edge and adding along arbitrary finite paths, as in Section 2 of [the finite calculation](SIX.md), gives symmetry of every directed divergence.

## 5. What the walk cannot read

For a stationary observation which is given by an equivariant map from the Poisson boundary, along the right walk $`X_j`$ the probability $`\nu_{X_j}(E)`$ tends almost surely to zero or one for each fixed event $`E`$. It is the conditional expectation of the corresponding indicator at infinity given the increments so far.

In the finite-block construction choose at identity two different incident active blocks $`C,C'`$. Take the sign event $`E`$ of an edge at identity in $`C`$. If the first step follows an edge of $`C'`$ and the walk never returns to identity, all subsequent vertices are in that branch of the Cayley tree. Rerooting in it can affect the joint law at identity only through the observation of $`C'`$, by the incidence tree construction. But the two active assignments are independent under $`J_1`$. Consequently $`\nu_{X_j}(E)=p`$ along this path for every $`j\ge1`$. The specified escape has positive probability by transience of simple walk on the tree.

Thus stationary equivariance and global divergence symmetry really do allow [the negative six-step quadratic form](SIX.md#3-a-six-step-certificate). The full Poisson observation problem needs additional input. The construction extends local edge-sign labelings on a tree by inserting an arbitrary reciprocal law on a whole path without breaking symmetry between paths. $`\square`$
