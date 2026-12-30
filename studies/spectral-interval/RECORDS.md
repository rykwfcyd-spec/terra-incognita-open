# Freely reduced subsequences of crossed edges

[Interval proof](PROOF.md) · [Norm bounds](LOCALIZE.md)

## 1. Two scales in a finite quotient

Take a free group $`F`$ with finite basis $`S`$. Enlarge the ambient free group to rank at least two if needed. We will choose two integers, first a separation $`R\ge2`$ and later a much larger girth bound $`D>2R+4`$. All graphs below have the undirected word metric for $`S\cup S^{-1}`$. For an edge use its unique positive orientation $`(x,a)`$ from $`x`$ to $`x\bar a`$, $`a\in S`$, writing a bar for the image of a letter in the group in use. Referring to the initial vertex of an edge always uses this orientation, also during a negative traversal.

Choose finite 2-group images of $`F`$ with surjections

```math
                    F\twoheadrightarrow B\twoheadrightarrow C
```

such that $`C`$ has no nonempty reduced relation of length $`\le 2R+4`$ and $`B`$ none of length $`\le D`$. For instance take [finite truncated polynomial images](../quotient-entropy/BOUNDARY.md#2-initial-systems-close-to-the-free-entropy) and, in choosing $`B`$, take also the diagonal with $`C`$. These word graphs have no loops, doubled edges or involutory letters. The sizes of the graphs are not bounded as $`R,D`$ grow.

Take one more finite 2-group image $`Q`$. For a word in $`F`$ record its endpoint in $`B`$ and the parity of traversals of every edge of $`B`$. Cancellation does not affect these data. The product translates the second parity vector by the first endpoint and adds it modulo two. The image $`Q`$ is thus a subgroup of a finite elementary abelian 2-group extended by $`B`$. It still has no nonempty reduced relation of length at most $`D`$. We use $`Q`$ as the pointer.

## 2. A map of the pointer into Euclidean space

Let $`E(B)`$ be the set of positively oriented edges of $`B`$. Put $`\phi(x)\in\{0,1\}^{E(B)}`$ equal to the parity vector of $`x\in Q`$, now regarded as a point of real Euclidean space. Define $`d_Q`$ by the marked word metric of $`Q`$. Then

```math
  \|\phi(x)-\phi(y)\|_2=1\quad\text{on edges},\qquad
  d_Q(x,y)\ge R\Longrightarrow\|\phi(x)-\phi(y)\|_2\ge\sqrt R.\qquad\text{(1)}
```

This is the short-distance wall argument for binary homology covers, compare [Arzhantseva, Guentner and Špakula, Proposition 3.11](https://www.mat.univie.ac.at/~arjantseva/Abs/CE-not-A.pdf#page=9).

Indeed the squared difference counts the support of the parity vector of $`x^{-1}y`$, since translation just permutes coordinates. If its size is less than $`R`$, this edge set in $`B`$ is a forest by the girth. Its odd-degree vertices are the start and end of a representing path if distinct, and there are none if they coincide. A nonempty forest having just two odd-degree vertices is one simple path, since each nontrivial component has at least two leaves and branching would give at least three leaves. With no odd vertices the set is empty. In either case there is a path from identity with the same endpoint and exactly these parities of length below $`R`$. Its word represents $`x^{-1}y`$ in $`Q`$. This proves (1).

Color the edges of $`Q`$ by their images in $`C`$, retaining the positive generator in the color. There are $`k=|C||S|`$ colors, fixed **before** $`D`$. Distinct edges of one color have initial vertices at distance at least $`R`$, since the vertices project to the same point in $`C`$ and have the same generator. Left translation by $`Q`$ permutes the colors.

## 3. What a record is

For a subset $`A`$ of the positively oriented edges $`E(Q)`$ take the free group with one basis symbol for each member of $`A`$. A word $`w`$ in $`F`$ traces a pointer path from identity in $`Q`$. Write down the name of each edge in $`A`$ it traverses, with exponent $`+1`$ in the positive direction and $`-1`$ in the negative direction, skipping all other edges. Freely reduce this list, obtaining $`r_A(w)`$. For $`A'\subseteq A`$, deleting all basis symbols not in $`A'`$ gives $`r_{A'}(w)`$ after reduction. Deletion here is a homomorphism of free groups. Thus it does not matter whether one first reduces the longer list.

Take any finite $`Q`$-invariant family $`\mathcal A`$ of such subsets. Retain the pointer endpoint $`q(w)`$ as well as all $`r_A(w)`$. For concatenation,

```math
 r_A(wv)=r_A(w)\,\bigl(q(w)\cdot r_{q(w)^{-1}A}(v)\bigr),
```

where the dot relabels edges by left translation. Adjacent inverse letters cancel in all records. Hence this is a homomorphism to a semidirect product of a finite product of free groups by $`Q`$. Denote its image by $`H_{\mathcal A}`$. It is admissible in the sense of [the interval proof](PROOF.md#3-the-class-preserved-by-refinement), also at two. Dropping an invariant collection of records gives an actual quotient. The formula also explains how to continue from any current state. Each coordinate appends the signed names of edges from the **actual** pointer position, with the same subset $`A`$ in absolute coordinates.

## 4. From one free word to a virtually abelian image

Initially allow every subset of a single color class. The whole collection is determined by the $`k`$ records of the full color classes and the pointer. This is because the smaller records are deletions of these. Eventually we will allow only singletons and the empty set. The image then has a finite-index abelian subgroup.

To interpolate, enumerate the translation orbits of unordered pairs of distinct edges of one color, including all such colors. At each step forbid one orbit $`\mathcal O`$ and discard exactly the currently allowed subsets containing a pair in $`\mathcal O`$. All families remain invariant and closed under taking subsets. For any one orbit, each edge has at most **two** partners. Indeed prescribing which endpoint of the unordered pair of edges is to be translated to a given edge determines the translator uniquely, as left translation acts freely on the positively oriented edges.

Here is the precise local lifting property. Let $`U\subset E(Q)`$ contain no pair of the newly forbidden orbit. Suppose a path using just edges of $`U`$ returns to its starting pointer and has trivial appended record for every set in the new family. Then it also has trivial appended record for every set in the previous family. Indeed for each old $`A`$, the set $`A\cap U`$ still belongs to the new family. Its list on this path is identical to the list for $`A`$, read in the smaller alphabet. In particular this statement works with arbitrary starting records, since returning to a starting word in a free group is equivalent to appending the identity.

## 5. A bound on the spread of pointers in the initial system

For a vertex of the initial image regard its $`k`$ full records as a point of a product of free trees, using distance equal to the **sum** of the word distances. A single free letter changes this distance by one. Denote the point by $`r(x)`$ and the pointer by $`q(x)`$. Then

```math
                         d_Q(q(x),q(y))\le d(r(x),r(y)).\qquad\text{(2)}
```

Indeed let $`c(x)`$ be the integer signed edge counts given by exponent sums of the full records, and take the boundary of each directed edge to be its terminal minus its initial vertex. We have

```math
   \partial(c(y)-c(x))=\delta_{q(y)}-\delta_{q(x)},\qquad
   \|c(y)-c(x)\|_1\le d(r(x),r(y)).
```

Evaluate the boundary on the distance function from $`q(x)`$, which changes by at most one across each edge. This proves (2). It is essential that the $`k`$ color classes **partition** the edges. Their number is independent of the large girth parameter, although the ranks of their free groups can be enormous.

[The next proof](LOCALIZE.md) uses (2) only for the first step and (1) for all subsequent steps.
