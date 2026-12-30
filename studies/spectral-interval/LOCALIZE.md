# Two localizations of the same Rayleigh quotient

[Interval proof](PROOF.md) · [Edge records and notation](RECORDS.md)

## 1. A comparison by retaining labeled transitions

Let $`G\to G'`$ be a quotient of marked images of $`\Pi`$. The walk uses the same symmetric law $`\mu`$ on $`\Pi`$ in both. In the graph of the walk on $`G'`$ keep the labels $`s\in\Pi`$ of the transitions, even if different labels have the same image. Right multiplication gives a transition $`v\to vs`$ of weight $`\mu(s)`$. Fix a finite symmetric list $`T`$ with mass at least $`1-\delta`$.

Suppose there is a random choice of retained transitions with the following properties.

- Only labels in $`T`$ are retained, and a transition and its reverse with inverse label are retained together.
- Each transition labeled in $`T`$ is retained with probability at least $`1-\epsilon`$, uniformly in its starting vertex.
- In each realization, every finite closed path of retained transitions has label product equal to identity also in $`G`$.

Then

```math
                          \rho_{G'}\le \rho_G+\delta+\epsilon.\qquad\text{(1)}
```

To prove this take any nonnegative finitely supported unit vector on $`G'`$. In each connected component of the retained graph, lift one vertex to $`G`$ and lift paths from it using their labels. The third condition makes the lift independent of the path, and projection shows it is injective. Distinct components project to disjoint sets, so these lifts together embed all retained transitions. Transfer the vector to the lift with value zero elsewhere. The sum of its retained quadratic contributions is bounded by the full quadratic form there, hence by $`\rho_G`$. This counts multiplicities correctly since each transition has its original label and weight. Take expectations. Every discarded label outside $`T`$ costs in total at most $`\delta`$ by Cauchy–Schwarz for translations, and the expected loss inside $`T`$ is at most $`\epsilon`$ in the same way. Taking the supremum proves (1).

Use the setting of [the finite refinement lemma](PROOF.md#4-the-finite-refinement-lemma). One coordinate, the image in $`\Gamma`$, is left unchanged. In the other coordinates we replace $`F^m\rtimes P`$ by $`H_{\mathcal A}^m\rtimes P`$. We call the $`m`$ free components rows. Right multiplication by a step first permutes the row words of that **step** according to the current permutation and appends them to the current rows. It does not reindex the previous data. The current permutation then advances by the step permutation. Throughout take

```math
        L\ge1
```

at least the sum of lengths of the reduced row words of each $`s\in T`$ before any replacement. For each step follow also the individual letters inside its row words. At the reverse transition the same rows traverse these letters in reverse with inverse signs, by the semidirect product inverse formula.

For a closed path in a new group the product is already identity in the unchanged coordinate and in the permutation. It suffices to show that each row has appended the identity in the preceding row group. Indeed its starting position in the preceding group can then be arbitrary over its projection. The row actions and the current permutation are exactly those used in multiplying the successive labels.

## 2. The first loss of information

Compare the original free rows with the initial system of [all subsets within colors](RECORDS.md#4-from-one-free-word-to-a-virtually-abelian-image). For each of the $`k`$ full color records in each row, take its free Cayley tree rooted at the identity. Fix an integer $`N\ge2`$. Choose a uniform residue modulo $`N`$ and cut all edges whose deeper endpoint has depth in that residue class. This partitions the tree into components of diameter at most $`2N`$. One may use separate independent residues for each tree. Each particular edge is cut with probability $`1/N`$.

Retain a transition labeled in $`T`$ if along its row spellings **no** tree edge crossed in any full record is cut. One letter traverses only one tree edge across these records. Therefore failure has probability at most $`L/N`$. This includes free cancellations, which are backward tree steps. The rule is symmetric.

On any path of retained transitions, in each fixed row all full records stay in their respective tree components even at intermediate letters. The full record tuple stays within sum distance $`2kN`$ of its initial tuple. By [the signed-flow estimate (2)](RECORDS.md#5-a-bound-on-the-spread-of-pointers-in-the-initial-system), all pointer sites of this row therefore stay in the ball of radius $`2kN`$ of its initial site in $`Q`$. Choose

```math
                              D>4kN+2 .
```

This ball is a tree because $`Q`$ has no reduced relation of length up to $`D`$. A closed path in the new group returns each pointer to its initial value. Each corresponding row word therefore traces a closed walk in a tree and freely reduces to identity. This is precisely the required lifting statement to the original group, regardless of the fixed extra coordinate. Formula (1) bounds the first increase by $`\delta+L/N`$.

## 3. Removing one orbit of pairs

Consider two successive systems with the later one forbidding the additional orbit $`\mathcal O`$ of pairs of edges. Use the map $`\phi`$ of [the pointer construction](RECORDS.md#2-a-map-of-the-pointer-into-euclidean-space). Choose a standard Gaussian vector $`Z`$ in its finite-dimensional Euclidean space, a number $`W>0`$, and an independent uniform $`U`$ on $`[0,W)`$. Give each pointer site the integer

```math
                   b(x)=\left\lfloor
                         \frac{\langle Z,\phi(x)\rangle+U}{W}
                         \right\rfloor .
```

For adjacent $`x,y`$, the chance that $`b(x)\ne b(y)`$ is at most $`1/W`$. Indeed condition on $`Z`$ and use the uniform shift. The expected absolute difference of the two scalar projections is $`\sqrt{2/\pi}`$. For $`d_Q(x,y)\ge R`$, the chance that $`b(x)=b(y)`$ is at most $`W/\sqrt R`$. Agreement requires a centered Gaussian of standard deviation at least $`\sqrt R`$ to have absolute value less than $`W`$, and the density bound gives the estimate.

Call an edge unusable when its positive initial vertex has the same integer as the positive initial vertex of **any** partner in $`\mathcal O`$. There are at most two partners, with initial vertices at distance at least $`R`$. So each edge is unusable with probability at most $`2W/\sqrt R`$. This bound does not count the number of translates globally.

Retain a transition labeled in $`T`$ if every individual letter in every row stays within one integer class and uses an edge that is not unusable. These tests depend on the absolute pointer path in the row and are unchanged under reversal. A union bound gives

```math
               \epsilon\le L\left(\frac1W+\frac{2W}{\sqrt R}\right).
```

In a connected path of retained transitions, all visited pointer sites of any one row have the same integer. Consequently the set of edges it uses cannot contain both members of a pair in $`\mathcal O`$. If the path closes in the new group, every current row record returns to its starting word. By [restriction to the used edges](RECORDS.md#4-from-one-free-word-to-a-virtually-abelian-image) every old row record does too. This proves lifting one step back. Thus (1) applies with the displayed bound **independently of the number and size of the remaining records**.

## 4. Order of choices

Given $`\eta>0`$ choose $`\delta<\eta/3`$ and the finite symmetric list first, obtaining $`L`$. Choose $`R`$ large enough that with $`W=R^{1/4}`$ the bound $`3LR^{-1/4}`$ is less than $`\eta/3`$. Choose $`C`$ and hence $`k`$ for this $`R`$. Take $`N`$ so large that $`L/N<\eta/3`$. Only now choose the finite quotient $`B`$ with $`D>\max(4kN+2,2R+4)`$ and its binary cover $`Q`$. The first and all subsequent increases are strictly less than $`\eta`$. The number of increases is finite, and no estimate on their sum is needed because we stop just before crossing a target. $`\square`$
