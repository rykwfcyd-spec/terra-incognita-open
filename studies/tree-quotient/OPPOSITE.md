# When an ascending word determines the entire descending tree

[The common law](LAW.md) · [Earlier arithmetic argument](DECAY.md)

## 1. The hypotheses and the conclusions

Consider a simple walk on a Cayley graph of degree $`d`$, with the two ratios on its full Poisson boundary. Use the compact space $`X`$ of normalized heights as in [the construction of the kernel](SYNCHRONY.md). Every direction has $`k`$ ascending choices and $`m=d-k`$ descending choices at each vertex, where $`q=m/k>1`$. In this note a word is a string of step labels. A descending tree records **all finite strings** that go down at every step from the root. Even if some vertices are identified in the graph, we retain the strings.

For a word $`w`$ of length $`n`$ and product $`g`$ let $`C_w^+,C_w^-`$ be the clopen tests $`H_g=n,-n`$, respectively. These say that the entire word goes up or down. An ascending word means one with $`C_w^+\ne\varnothing`$. Suppose
```math
        u(w):=q^n\nu(C_w^+)=\nu(C_w^-),\qquad
        c_*:=\inf_{w\ \mathrm{ascending}} u(w)>0.\qquad\text{(1)}
```
We include the empty word. Section 2 derives (1) from eventual agreement and a lower bound for the kernel. The remaining statements require only (1) on the indicated boundary.

* Choose a direction of law $`\nu`$ and always take a uniform ascending step. These labels are stationary. Each possible word of length $`n`$ has probability between $`c_*m^{-n}`$ and $`m^{-n}`$.
* Some finite ascending word has weight exactly $`c_*`$. Once a word has this weight, every possible extension on either end has the same weight. There are exactly $`m`$ choices on each end.
* Seeing any such word ascend determines the direction's **entire descending tree**. Almost every direction admits such an ascending word. In fact almost every random ascending path eventually displays one as an initial segment.
* If every direction admits such a word, then $`q`$ is an integer. The same holds if only finitely many different descending trees have positive probability.

For the comparison with symbolic dynamics, the probability bounds are Gibbs bounds for the constant potential, as treated for balanced shifts by [Baker and Ghenciu](https://arxiv.org/pdf/1411.7167#page=1). We use more than those bounds. In (1) the normalized ascending probabilities are actual probabilities of the *same words* descending. In particular they decrease under extension at either end.

## 2. How opposite pairs give the uniform bound

Assume [eventual agreement](SYNCHRONY.md) and suppose the common law of $`B_\xi`$ from [the reversal theorem](LAW.md) is bounded below. It then has a least value $`b`$ of positive probability $`c`$, by the lattice property. For each fixed $`\xi`$, call $`z`$ opposite if $`B_\xi(z)=b`$. On this set, almost surely,
```math
                           H_g(\xi)+H_g(z)\le0\qquad(g\in G).
```
Indeed their sum subtracted from $`B_\xi(z)`$ gives $`B_{g^{-1}\xi}(g^{-1}z)`$ by the change of variables, which is at least $`b`$ by equivalence of all the measures. There are only countably many $`g`$. For $`\xi\in C_w^+`$ this proves $`\nu(C_w^-)\ge c`$. The first equality of (1) follows from the [fluctuation identity](LAW.md#1-a-fluctuation-identity).

This argument uses a lower bound on $`B`$, not an upper bound on disagreements at every path. It does not assume the equality $`c_*=c`$.

## 3. A word of minimum weight

Let $`w^{-1}`$ denote the reversed string of inverse labels. Changing basepoint gives
```math
             \nu(C_{w^{-1}}^-)=q^n\nu(C_w^+)=u(w).
```
Thus $`u(w^{-1})=u(w)`$ by (1). The masses $`u`$ cannot increase on appending a letter since the descending tests are nested. They cannot increase on prepending one either, by inversion. We have
```math
           \sum_s u(ws)=m u(w),\qquad \sum_s u(sw)=m u(w).\qquad\text{(2)}
```
For the first identity count the $`m`$ continuations of each descending string, and use inversion for the other. More precisely,
```math
           u(sw)=q^n\nu(C_w^+\cap\{H_{s^{-1}}=-1\})\qquad\text{(3)}
```
by translating $`C_{sw}^+`$ by $`s^{-1}`$, which multiplies its probability by $`q`$.

Under an ascending step the viewpoint $`s^{-1}\xi`$ again has law $`\nu`$. Indeed each label contributes $`1/(qk)`$ times the restriction of $`\nu`$ to the inverse label being descending. These sum to $`\nu`$. The word probability is $`k^{-n}\nu(C_w^+)=m^{-n}u(w)`$. The topological and measure entropies per label are both $`\log m`$ by counting and taking logarithms. Conditional on the direction, the label choices contribute $`\log k`$ per step.

If $`u(w)<(1+1/m)c_*`$ and $`u(w)>0`$, the number of positive children on either side is at least $`m`$ by (2) and monotonicity. It is less than $`m+1`$ by the uniform lower bound. Each child therefore has weight $`u(w)`$ and this argument repeats on all its descendants. To conclude that the infimum is attained, one must still connect the different words. We give that step explicitly.

Call any positive word in this range stable. For such a word $`w`$ let $`W_w`$ be the open union of positive ascending tests for strings containing $`w`$. This set has positive measure. It is preserved by every descending move, since the inverse letter can be prepended to any such ascending string. The kernel of uniform descending moves preserves $`\nu`$ by the reversed version of the viewpoint calculation above. Hence the indicator of $`W_w`$ agrees almost surely across every descending move. By inversion and equivalence it agrees almost surely across every step. Ergodicity of the Poisson boundary gives $`\nu(W_w)=1`$. For example an invariant event gives a constant conditional probability on every walk prefix, hence has probability zero or one.

For two stable words, their sets $`W_w`$ meet, but two ascending strings for the same direction need not concatenate. We instead use the stationary path of ascending labels. It is ergodic. To verify this, let $`h(\xi)`$ be the conditional probability of a shift-invariant path event given the initial direction. It is bounded and harmonic for the ascending viewpoint kernel. Stationarity and equality in the integrated quadratic Jensen inequality give equality of $`h`$ across every ascending move almost surely. By inversion it is invariant, hence constant. On each initial history including the initial direction the conditional probability of the invariant event is this same constant by the Markov property. Martingale convergence proves ergodicity. There is positive probability of observing either stable word, so by the ergodic theorem almost every path contains both. A finite block containing them has the weight of each by stability on both ends. Thus all stable words have the same weight, necessarily $`c_*`$. Almost every path has a prefix of this weight.

## 4. Reading an infinite descending tree

Take a minimum word $`w`$. Exactly $`m`$ labels can precede it. Equation (3) shows that on $`C_w^+`$ their inverses are all descending, hence they are precisely the descending labels. Almost sure equality here implies pointwise equality on this clopen set since $`X`$ is the support. After one of these descending steps, say $`t`$, the direction belongs to $`C_{t^{-1}w}^+`$ at the new viewpoint. The longer word is still minimum. Repeat at every branch. This determines the full descending tree on $`C_w^+`$.

There are countably many such cylinders and their union has full measure. Write $`b_i>0`$ for the masses of the distinct descending trees of positive probability. In tree $`i`$ the low labels and their descendant trees are deterministic. Write $`T_t i`$ for the descendant tree after a low label $`t`$. It too has positive mass by equivalence. For any label $`s`$ ascending at tree $`i`$,
```math
                q b_i=\sum_{j:\ s^{-1}\ {\rm low\ in}\ j,
                                      \ T_{s^{-1}}j=i} b_j .\qquad\text{(4)}
```
Indeed $`s^{-1}`$ applied to the class $`i`$ multiplies its mass by $`q`$ and gives precisely the indicated union up to a null set. Select one such label for each $`i`$. For finitely many trees, (4) makes $`q`$ an eigenvalue of a finite integer matrix. Being rational, it is integral. If every direction admits a minimum word, compactness gives a finite subcover of the minimum cylinders, so there are only finitely many trees. $`\square`$

## 5. What this leaves open

The common law on finite products of regular trees is bounded below by the sum of its coordinate minima. A word moving toward an end at least once in each coordinate determines all first edges of that direction and hence the descending tree. Words missing a coordinate need not do this, even if very long. In general a conull open union of cylinders need not cover a compact space. A countable system (4) by itself is insufficient for the finite-matrix argument. The earlier exponential upper bound on the tails of $`B_\xi`$ leaves the existence of a lowest value open.

## 6. Only finitely many word weights occur

Under (1), the positive values of $`u`$ form a **finite set of rational numbers**. Their ratios to $`c_*`$ have denominators with prime factors at most $`m`$.

Suppose first there is an infinite strictly decreasing sequence of values. Let $`a`$ be the infimum of the limits of all such sequences, so $`a\ge c_*>0`$. Every interval immediately above $`a`$ contains values. Choose a strictly decreasing sequence $`b_i\to a`$.

Each $`b_i`$ can be kept unchanged under a finite series of extensions to a word for which at least one positive child on one end has smaller weight. Indeed an ascending path in the stationary ergodic process displays both the original word and a minimum word. Extend to include both, stopping just before the first decrease. Take a subsequence with a fixed number $`r`$ of positive children at the indicated end. There must be at least $`m+1`$ by (2). List their weights in decreasing order and pass to limits $`b_{ij}\to a_j`$ for every position. Then
```math
c_*\le a_j\le a,\qquad \sum_{j=1}^r a_j=ma .
```
At most $`m-1`$ of the $`a_j`$ equal $`a`$. If $`a_j\lt a`$, eventually $`b_{ij}\le a_j`$, since otherwise the values above $`a_j`$ would have a strictly decreasing subsequence tending to $`a_j`$. Thus for large $`i`$,
```math
m(b_i-a)=\sum_j(b_{ij}-a_j)\le(m-1)(b_i-a),
```
a contradiction.

From a given weight there are only finitely many possible ordered lists of child weights. Otherwise take a sequence of distinct lists and successively take monotone subsequences in each coordinate. Absence of an infinite strict decrease allows each coordinate to be nondecreasing. Their sum is fixed, which forces every coordinate to be constant. The tree of strict positive decreases from 1 is therefore finitely branching with no infinite ray. It is finite. Every positive value occurs on it by omitting steps without a change.

Finally, at any nonminimum weight $`b`$ choose the word just before a decrease as above. If it has $`j`$ children of the same weight, then $`(m-j)b`$ is a sum of smaller positive weights with multiplicities, and $`0\le j\lt m`$. Proceeding in increasing order gives the claimed denominators for $`b/c_*`$. Since the largest weight is 1, this proves rationality. The argument bounds the number of strict decreases along any chain of extensions. A run of equal weights can be arbitrarily long, and equal weights can belong to different descending events.

## 7. Time to a minimum word and entropy of the descending tree

Under (1) there is an integer $L\ge1$ such that every direction admits a **descending** minimum word of length at most $L$. For a uniform choice among descending steps at each vertex, let $\tau$ be the first length at which the prefix has weight $c_*$. For every starting direction,

$$
                  \Pr(\tau>n)\le (1-m^{-L})^{\lfloor n/L\rfloor}.
$$

For uniform ascending steps the same estimate holds when the initial direction has law $\nu$. The masses of the descending trees in Section 4 satisfy $\sum_i b_i^\alpha<\infty$ for some $0<\alpha<1$. In particular the tree has finite Shannon entropy.

To see the uniform bound, fix a direction $\xi$. The [compatibility section](COMPATIBLE.md#1-a-closed-relation-of-constant-mass) has mass $c_*>0$, so it contains a direction with an ascending minimum word. This word descends at $\xi$. Its descending test is open. A finite subcover of the compact support gives $L$. If $c_*=1$ the empty word already suffices.

At the start of each block of $L$ steps, the conditional chance of following one of these words is at least $m^{-L}$. Every realized descending prefix has positive weight by full support. Once it contains a minimum word it has minimum weight by monotonicity at both ends. Multiplying the conditional bounds proves the estimate. Under $\nu$, the descending and ascending probabilities of a given word of length $n$ are respectively $m^{-n}\nu(C_w^-)$ and $k^{-n}\nu(C_w^+)$. They agree by (1), so the prefix estimate transfers to stationary ascent.

Stop the ascending path at its first minimum prefix. By Section 4 the stopped word determines the descending tree at the initial direction. Each such word of length $n$ has mass $c_*m^{-n}$. The sum of the $\alpha$ powers of the stopped word masses is therefore

$$
             c_*^{\alpha-1}\sum_{n\ge0} m^{n(1-\alpha)}\Pr(\tau=n).
$$

Choose $\alpha<1$ close enough to one that $m^{L(1-\alpha)}(1-m^{-L})<1$. The series converges. Grouping words by their tree can only decrease this sum, and $-x\log x=O(x^\alpha)$ on $(0,1]$. The cover uses descending tests. Whether every direction admits an ascending minimum word remains the question in Section 5.
