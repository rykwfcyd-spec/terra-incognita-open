# When two likelihood ratios force an ordinary tree step

[Clock question](JOINT.md) · [Approximation proof](TREE-LIMIT.md)

## 1. The result

Let $`T`$ be a regular tree of degree $`b+1`$ with $`b\ge 2`$. Write $`\Omega`$ for its ends and $`\omega_v`$ for the probability on $`\Omega`$ choosing uniformly at vertex $`v`$ and uniformly among the $`b`$ continuations thereafter. For each state $`x`$ give a probability $`\nu_x`$ on the ends. On a move to $`y`$ both probabilities are viewed on the **same** tree. Assume

* stationarity and reversibility up to changes of tree coordinates,
* harmonicity $`\mathbb E_x\nu_y=\nu_x`$,
* finite mean relative entropy $`D(\nu_x\Vert\omega_v)`$ at designated vertices (which can depend on the type).

For example, the states can be a finite set of types, with an automorphism of $`T`$ attached to a move to place the new type in the old coordinates. The law of the stationary move $`(x,g,y)`$ is unchanged by $`(x,g,y)\mapsto(y,g^{-1},x)`$, and $`\nu_y`$ in old coordinates means $`g_*\nu_y`$. All arguments allow standard Borel type spaces and kernels of moves. Apply the successive coordinate changes when comparing different times.

**Theorem.** If on almost every move
```math
                    d\nu_y/d\nu_x\ \in\ \{q,q^{-1}\}
                    \qquad (q>1)
```
with equivalent measures, then $`q=b`$. Almost surely each $`\nu_x`$ is $`\omega_{v(x)}`$ for a vertex, and the projected move goes to a uniform neighbor. Splitting the transitions among copies of these vertices is allowed.

**Stable version.** Keep the same $`b`$ along a sequence. For example each experiment may use arbitrary finite cuts of the ends with positive masses and uniform continuations. The number of types, number of destinations, depth of the cuts and number of distinct masses are unrestricted. Take finite *mean* relative entropy at the designated vertex of each type within each experiment. Suppose

1. the relative entropies there form a tight family under the stationary laws,
2. on sampling a stationary move and independently an end from the departure law given the departure state, the absolute log ratio converges to $`\log q>0`$ in $`L^1`$.

Then $`q=b`$. We can choose vertices for all the types so the relative error in the following sense vanishes. The total variation distance from the visual law at the chosen vertex goes to zero in probability **if the densities are also compact in $`L^1`$ in probability**. Without that additional condition we claim weak convergence to the visual profile in centered coordinates. The projected moves go to neighbors with probability tending to one. See [the limit argument](TREE-LIMIT.md) for precise choices.

Thus even the equality $`q^L=b`$ does not make a walk out of $`L`$ steps per tree level under these hypotheses. The theorem is for actual harmonic directions on a fixed regular tree. A finite clock need not furnish such a representation.

## 2. A potential for one law

Put $`l=\log b`$ and write $`(\xi|\eta)_v`$ for the number of common initial edges of the two rays from $`v`$. Define
```math
 U_v^\nu(\xi)=2l\int(\xi|\eta)_v\,d\nu(\eta),\qquad
 G_v^\nu=\log(d\nu/d\omega_v)-U_v^\nu .
```
The latter function is used $`\nu`$-almost everywhere. Changing $`v`$ changes $`G`$ only by a constant. Indeed if $`w`$ is adjacent and $`s(\xi)`$ is $`1`$ in its direction, $`-1`$ otherwise, then $`d\omega_w/d\omega_v=b^s`$ and
```math
 (\xi|\eta)_w-(\xi|\eta)_v=-(s(\xi)+s(\eta))/2.
```
The change in $`G`$ is $`l\int s\,d\nu`$.

For a fixed finite-entropy law the potential is continuous and bounded. To see this, the contribution past depth $`m`$ is supported on one depth-$`m`$ cylinder. Apply $`a t\le a\log a-a+e^t`$ there with $`a=d\nu/d\omega_v`$, $`t=(l/2)((\xi|\eta)_v-m)`$. The integral of $`e^t`$ on that cylinder is $`O_b(b^{-m})`$ uniformly, and the integral of $`a\log_+a`$ tends uniformly to zero by absolute continuity of its integral. The truncated potential is locally constant. Also $`\int |G|\,d\nu\le C_b(1+D(\nu\Vert\omega_v))`$ by the same argument at depth zero.

## 3. The equation forced by a stationary walk

Here is the static classification needed in the proof. For the probabilistic deduction, including why the densities must be positive, see [the limit argument](TREE-LIMIT.md). If $`\nu`$ is equivalent to the visual measure and
```math
                   \log(d\nu/d\omega_v)=U_v^\nu+\text{constant},       \qquad\text{(1)}
```
then $`\nu`$ is one of the following.

* A uniform view $`\omega_z`$.
* The view from the midpoint of an edge, giving each side mass $`1/2`$ and using uniform continuations on each side.

Both kinds satisfy (1). The assertion includes densities of arbitrarily large finite relative entropy.

**Proof.** Choose a median vertex, meaning that all its outward components have mass at most $`1/2`$. To find one, keep going into any component of mass over $`1/2`$. This cannot continue forever because a ray would give an atom. Root the tree there. By (1) the density has a continuous strictly positive version with some upper bound $`M`$.

It is constant within every sufficiently deep cylinder. In a depth-$`m`$ cylinder $`C`$ let $`A`$ be its density oscillation. Contributions to $`U`$ through level $`m`$ are the same throughout $`C`$. In the remaining terms a constant density on $`C`$ contributes identically at all points of $`C`$. Subtract the minimum there to bound the oscillation of $`U`$ by $`2l A\omega_v(C)/(b-1)`$, summing a geometric series. By (1) this bounds $`A/M`$. At large depth it forces $`A=0`$.

If one of the first-level cylinders is nonuniform, choose a deepest nonuniform cylinder below or at that level. Its $`b`$ children have uniform continuations. Let their masses be $`m_i`$, with sum $`s\le1/2`$. Subtract (1) on different children. The terms starting with the chosen child sum to $`m_i b/(b-1)`$ before multiplication by $`2l`$. Thus
```math
             \log m_i-\lambda m_i=\text{constant},
                    \qquad \lambda=2b\log b/(b-1).
```
There can be only two values by strict concavity. If their ratio is $`r>1`$, the smaller is $`\log r/(\lambda(r-1))`$. Consequently
```math
 \lambda s\ \ge\ (r+b-1)\frac{\log r}{r-1}
                         \ >\ \frac{b\log b}{b-1} .
```
For $`r\le b`$ use the decrease of $`\log r/(r-1)`$ and $`r+b-1>b`$. For $`r\ge b`$ use the increase of $`r\log r/(r-1)`$. This contradicts $`s\le1/2`$.

At the median the same scalar equation now holds for the $`b+1`$ masses. If two different values occur and $`k`$ are large, then
```math
              (kr+b+1-k)\frac{\log r}{r-1}=\lambda .
```
If $`r\ge b`$ and $`k\ge2`$ then the left hand side exceeds $`2r\log r/(r-1)\ge\lambda`$. For $`k=1`$ the median condition gives $`r\le b`$. Throughout $`1<r\le b`$ the left hand side is at least $`(r+b)\log r/(r-1)`$, strictly more for $`k\ge2`$. This last function is strictly decreasing on $`(1,b]`$ to $`\lambda`$. Indeed its derivative has the sign of $`(r+b)(r-1)/r-(b+1)\log r`$, which vanishes at one and has derivative $`(r-1)(r-b)/r^2`$. Thus only $`k=1,r=b`$ is possible, giving the midpoint solution. Direct substitution checks both types. $`\square`$

## 4. Comparing two solutions

Call the vertex or midpoint found in Section 3 the center, using geometric edges of length one. If the centers agree the ratio is one. If the open segment between them contains a vertex, there are at least three different ratios. Indeed take ends continuing beyond each end of the segment and ends leaving sideways at the interior vertex. Relative to the view from that vertex the first center gives a strictly greater density towards itself than on all other sides, and likewise the second center in its own direction. This follows by multiplying neighboring ratios and, for the last half edge, using the midpoint formula. Thus the three ratios are strictly ordered. If one center is a vertex and the other an incident midpoint, the ratios in one orientation are $`(b+1)/2`$ and $`(b+1)/(2b)`$. Their product exceeds one.

This leaves only adjacent vertices, with ratios $`b,b^{-1}`$. For harmonicity in any one direction its projected probability $`t`$ must satisfy $`t b+(1-t)/b=1`$, giving $`t=1/(b+1)`$.

## 5. Relation to previous arguments

Here the subtraction of potentials works even with infinitely many destinations and unrestricted density values. Its probabilistic input is a two-valued derivative, as in [Gouëzel, Mathéus and Maucourant, Proposition 2.4](https://arxiv.org/pdf/1209.3378#page=6). Their proposition supplies a reason to study that derivative on boundaries of group walks. It does not assume the present regular-tree coordinates.

At the median, the scalar equation is exactly the critical point equation of a mean-field Potts free energy with $`b+1`$ colors at its coexistence temperature, using the convention of [Cuff et al., Sections 1 and 2](https://arxiv.org/pdf/1204.4503#page=5). The calculation above includes stationary points other than minima. The two models meet because the shared initial path of independent rays has a geometric tail. The [entropy inequality](TREE-ENERGY.md) makes the correspondence quantitative.
