# An integer branching ratio under the posterior gap alone

[Cuts and commensurability](WALLS.md) · [Reciprocity](RECIPROCITY.md)

## 1. Statement

Take a symmetric finitely supported generating walk with Poisson boundary $`(B,\nu)`$ and with all step densities equal almost surely to either $`q`$ or $`1/q`$ for one $`q>1`$. Put $`p=1/(1+q)`$ and $`u=1-2p`$. For every edge $`e=(x,xs)`$ let $`A_e`$ be the event where the step from $`x`$ to $`xs`$ multiplies density by $`q`$. Suppose that
```math
                  \nu_z(A_e)\notin(p,1-p)\qquad\text{for all }z,e.\qquad\text{(1)}
```

**Theorem.** Then $`q`$ is an integer. There is no assumption on the stabilizers. The conclusion is conditional on (1), as distinct from the two-valued density hypothesis.

We use [the wall results](WALLS.md). A wall is an unordered pair $`\{A_e,A_e^c\}`$. A choice of one event $`A`$ gives its orientation. The side $`\sigma_A(z)=\mathbf1_{\{\nu_z(A)\ge1-p\}}`$ changes exactly on edges of this wall, from zero to one on the edges with high event $`A`$. The stabilizer $`H_A`$ fixes the oriented event modulo null sets. The classes of walls for commensurability of these stabilizers are invariant as a partition. At every vertex the sum of the weights of the high steps in each class separately is $`p`$ times the total weight of the steps in that class, almost surely.

## 2. Work in one component

Choose one class $`\mathcal C`$ and retain only edges with wall in $`\mathcal C`$. Choose a connected component $`U`$ with at least one edge and a vertex $`o`$ in it. Let $`L`$ be the subgroup of left translations preserving the class and the component. It has finitely many vertex orbits on $`U`$. Indeed each vertex has an outgoing step in the component. Two vertices with a shared outgoing label in this class are carried into one another by a translation preserving the class, since the translation takes the first wall to the second. It then preserves the component.

Use the stochastic kernel $`P_U`$ which redirects all omitted step weights to holding. It is symmetric, and
```math
             \sum_z P_U(x,z)\nu_z=\nu_x
```
by the separate balance in $`\mathcal C`$. At each vertex the retained step mass is at least the smallest positive step weight $`a`$. All the walls and orientations considered below occur in $`U`$. There are finitely many orbits of them under $`L`$.

For an orientation $`A`$ let $`J_A=H_A\cap L`$. These subgroups are pairwise commensurable, since the $`H_A`$ are. In particular **every** oriented wall of $`U`$ has finite orbit under $`J_A`$. Also $`J_A\backslash U`$ injects into $`H_A\backslash G`$ on vertices. An element of $`H_A`$ carrying a vertex of $`U`$ into $`U`$ preserves the class and hence the component.

## 3. A bound on each coset graph

Fix $`A`$. On $`J_A\backslash U`$ there is a function $`b`$ of edge differences bounded by one with
```math
                       P_U b-b\ge au .\qquad\text{(2)}
```
Here $`P_U`$ also denotes the induced kernel on the quotient. To see this, first choose a typical boundary point $`\xi`$ for all the countably many identities and their translates. Use the height $`x\mapsto\log_q K_x(\xi)`$, where $`K_x=d\nu_x/d\nu`$. Its increment along an edge is $`+1`$ on the high event and $`-1`$ otherwise. Negate the height for (2). The drift is $`u`$ times the retained mass by separate balance.

Average its **increments** over $`J_A`$ as follows. For each finite list of edges average their signs after simultaneous translation over the finite orbit of the tuple of oriented walls. These averages are consistent under deletion of entries since an equivariant map of finite transitive sets sends uniform measure to uniform measure. Thus the averaged increments are invariant under $`J_A`$, sum to zero on closed paths and still obey (2). On integrating them on $`U`$ we obtain a height. Under each $`j\in J_A`$ it changes by an additive constant. That constant is zero. Indeed choose a path from $`o`$ to $`jo`$. All the translates of this path by powers of $`j`$ together use only finitely many walls because their $`J_A`$-orbits are finite. Over a concatenation from $`o`$ to $`j^n o`$, repeated uses of one wall alternate in direction and cancel in pairs, also for the averaged increments. The height difference is therefore bounded independently of $`n`$. The constant must vanish. This proves (2) on the quotient.

The gradient bound and (2) imply for finitely supported real $`w`$ on this quotient
```math
                 au\|w\|_2^2\le\langle (P_U-I)b,w^2\rangle
                              \le\sqrt2\,\|dw\|\,\|w\|_2.\qquad\text{(3)}
```
Use summation by parts, $`|db|\le1`$, and Cauchy–Schwarz on differences of squares with the [energy normalization](WALLS.md#3-a-finite-cut-on-a-possibly-infinite-quotient). The quotient is symmetric for counting measure since the steps are label bijections on the full coset graph, and deleting undirected edges in an invariant way keeps symmetry.

We need the consequence
```math
             \sum_{z\in J_A\backslash U}
                      |f_A(z)-\sigma_A(z)|^2<\infty,\qquad f_A(z)=\nu_z(A).\qquad\text{(4)}
```
On $`H_A\backslash G`$ the gradients of $`P^n\sigma_A-\sigma_A`$ are bounded in norm, the functions have finite support and converge pointwise to $`f_A-\sigma_A`$ by [the cut proof](WALLS.md#3-a-finite-cut-on-a-possibly-infinite-quotient). Restrict them to the injected coset graph. This cannot increase energy. Use (3) and Fatou. The approximants here use the **original** walk, so (4) does not require an identification of the Poisson boundary for the walk restricted to $`U`$.

## 4. How often a distant vertex sees a different drift

For $`x,z\in U`$ let $`D(x,z)`$ count their differing wall sides in $`U`$. It is finite since an edge of a path can change only one side. For an oriented wall $`E`$ define $`f_E,\sigma_E`$ as above. For fixed $`x`$ and each $`\epsilon>0`$, only finitely many orientations $`E`$ in $`U`$ satisfy
```math
                           |f_E(x)-\sigma_E(x)|>\epsilon .\qquad\text{(5)}
```
Indeed use one representative $`A`$ of each of the finitely many orbits. For $`E=gA`$, $`g\in L`$, test (4) at $`g^{-1}x`$. Distinct $`gA`$ give distinct $`J_A`$-orbits of $`g^{-1}x`$ because the left action is free on group vertices. This proves (5). In addition the exceptional list can be chosen jointly for **all** $`x\in J_{A_0}o`$ at any one fixed $`A_0`$. Just take the union of the finitely many $`J_{A_0}`$-orbits of the original exceptions at $`o`$.

Define the drift function on $`U`$
```math
      b_x(z)=(P_U-I)D(x,\cdot)(z)
          =\sum_{s:\, (z,zs)\text{ retained}}\mu(s)(1-2\sigma_{A_{(z,zs)}}(x)).
```
Replacing the sides here by $`f_{A_{(z,zs)}}(x)`$ gives exactly $`u`$ times the retained mass at $`z`$ by separate balance integrated against $`\nu_x`$. The original value and this replacement belong to two **fixed finite** sets of numbers since the step support is finite. Hence they agree exactly if all the errors in (5) for these orientations are sufficiently small. Choose such an $`\epsilon`$ once.

As $`x`$ ranges over $`J_{A_0}o`$, the functions $`b_x`$ on the **entire component** therefore take only finitely many distinct forms. Indeed away from the vertices incident to the joint exceptions they are fixed. At a vertex with an exceptional orientation $`E`$ on label $`s`$, all other orientations in its retained star are from a fixed finite list. Two such vertices for the same $`E,s`$ are related by $`J_E`$, and $`J_E`$ has finite orbits on the walls. There are only finitely many choices of $`E,s`$. The dependence on $`x`$ is thus through finitely many bits.

Suppose $`b_x=b_y`$. Then $`D(x,\cdot)-D(y,\cdot)`$ is harmonic. It depends only on the finitely many walls separating $`x,y`$. On the quotient by the intersection of their $`J_E`$ it has gradient of finite support, since each such wall has finitely many edge orbits there by commensurability. A harmonic real function with finitely supported gradient on a connected symmetric graph is constant. Indeed summation by parts uses only the endpoints of those finitely many edges and gives zero for its energy. Evaluating at $`x`$ and at $`y`$ gives $`D(x,y)=0`$. The no-separating-wall case is immediate.

It follows that $`J_{A_0}o`$ has only finitely many different side assignments. The same proof applies with any base vertex in $`U`$ and any wall $`A_0`$ in it.

## 5. Finite carriers after identification

Identify vertices of $`U`$ with identical side assignments, obtaining a connected graph $`Y`$ on which $`L`$ acts with finitely many vertex orbits. Two identified vertices have **identical boundary measures**. Along a path the log density ratio is a sum of signed wall variables $`2\mathbf1_E-1`$ times $`\log q`$. Every wall crossed an even number of times cancels. Each edge of $`Y`$ still changes exactly one side and has a well-defined high event.

The graph is locally finite. Indeed at an identified vertex, every possible outgoing high event has probability $`p`$ under its measure and side zero. Use (5) with $`\epsilon< p`$ to get only finitely many possibilities, and each determines the neighboring side assignment. The carrier of any wall in $`Y`$ is finite. For a fixed orientation $`A`$ and label $`s`$ in $`U`$, all the edges with that label and high event form one $`J_A`$-orbit if present. By Section 4 their endpoints have only finitely many images. Taking both orientations and all labels proves the claim. Hence carrier diameters in $`Y`$ are uniformly bounded by some $`D_0`$ by the finite number of wall orbits.

A typical boundary assignment of bits is in the closure of the vertex assignments of $`Y`$ in the product topology. To verify this, start at $`o`$ and walk with $`P_U`$. The distribution on any quotient $`J_E\backslash U`$ escapes finite sets in Cesàro mean by (3), for instance by the spectral theorem at eigenvalue one. Hence by (4) the mean of $`|f_E(z)-\sigma_E(z)|`$ along the walk goes to zero in Cesàro mean. Given $`z`$, sample a boundary point with law $`\nu_z`$. Its label at $`E`$ disagrees with $`\sigma_E(z)`$ with exactly this probability. Its marginal law is $`\nu_o`$ by stationarity on $`U`$. A union bound on each finite list and countably many cylinder tests prove the claim. It holds for every $`\nu_x`$ by equivalence.

## 6. The last wall certifies all old decisions

At every vertex of $`Y`$ fix any ordering of its neighbors. Starting at the image of $`o`$, a typical boundary point $`\xi`$ specifies an infinite path by always taking the first edge on which the high event holds at $`\xi`$. There is such an edge by separate balance at a representative in $`U`$. Every step flips a bit toward the boundary assignment. Thus no wall is crossed twice and the path is geodesic in $`Y`$, since a step can change only one side.

Write $`z_0,\ldots,z_n`$ for any prefix of positive probability and $`E_n`$ for the event of taking this prefix. Under the boundary measure at $`z_n`$ the event $`E_n`$ has mass
```math
                             w_n=q^n\nu_o(E_n)>0\qquad\text{(6)}
```
since the density ratio multiplies by $`q`$ at every selected step on $`E_n`$. We show that all such $`w_n`$ belong to one finite set.

Each decision tests the chosen edge and the edges earlier in the ordering. Keep just the last $`2D_0+4`$ decisions (or all if fewer). Consider a test from an older decision at $`z_i`$ on a wall $`B`$. Let $`C`$ be the last chosen wall, oriented toward $`z_n`$. Since the path is geodesic, their diameters are at most $`D_0`$, and $`n-1-i\ge 2D_0+4`$, a path of length at most $`D_0`$ from $`z_i`$ to any point of the carrier of $`B`$ cannot meet the carrier of $`C`$, and likewise a path of length at most $`D_0`$ in the other comparison. Thus all of the carrier of $`B`$ is on the old side of $`C`$, and all of the carrier of $`C`$ has one common $`B`$-side, say $`b`$.

Every vertex on the new side of $`C`$ has $`B`$-side $`b`$. Otherwise the set with new $`C`$-side and opposite $`B`$-side would be nonempty and closed under adjacency, since no edge there can change either bit. This contradicts connectedness. By Section 5 the same implication holds almost surely for boundary assignments. Consequently the final high event alone forces the earlier test on $`B`$ to have a fixed answer. It must be the recorded answer since $`E_n`$ has positive mass. This applies to every discarded test.

Under $`\nu_{z_n}`$ the only remaining tests are on a bounded neighborhood of $`z_n`$. There are finitely many vertex orbits under $`L`$, the graph is locally finite and the laws and wall events transform equivariantly. Thus even allowing arbitrary choices of local orderings there are only finitely many possible masses of these events. This proves the finiteness assertion, including $`w_0=1`$.

For each positive value $`w`$ choose one prefix having that value. Its positive-probability children have values summing to $`q w`$ by (6), since they partition the prefix up to null sets. Therefore the vector of these finitely many positive values is an eigenvector of a nonnegative **integer** matrix with eigenvalue $`q`$, using child counts as entries. This makes $`q`$ an algebraic integer. It is rational by [the single-vertex argument](ARITHMETIC.md#1-the-obstruction), hence an integer. $`\square`$

The proof uses only the posterior gap, not positive semidefiniteness of any interaction. The outstanding step in removing (1) is to exclude intermediate posterior probabilities for every translated step event, or to find a different route to the arithmetic conclusion.
