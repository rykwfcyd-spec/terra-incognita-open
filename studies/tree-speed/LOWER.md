# Reading a lower bound from any shortest path

[Groups and costs](WINDOWS.md) · [Estimates for visits](VISITS.md) · [Upper bound](UPPER.md) · [Range theorem](PROOF.md)

Let $`v(P)`$ be the limit of the expected word distance divided by time for the system $`P`$. It exists by subadditivity. For $`R>10W`$ we prove

```math
 \limsup_n M_R(Q,n)
 \le v(A_{Q,W,R})+ C_d \sqrt{W/R+(3/4)^W}.                         \qquad\text{(1)}
```

Here $`Q`$ is any finite replacement retaining the individual switch parities.

## 1. A deterministic charge to the path

For each $`I`$ reduce the word in the free product

```math
                       Q(I)*(Q(I_-)\times Q(I_+)).
```

For every remaining syllable $`g`$ in the first factor charge $`m_I^Q(g)`$. Every path representing the same endpoint pays at least the sum of all these charges divided by $`W`$.

Indeed, in any representing path split the visits to the three intervals into alternating blocks of middle and outside visits, ignoring visits elsewhere. Each remaining middle syllable comes from some middle blocks in chronological order, and their spans for distinct remaining middle syllables are disjoint. This follows by erasing identities and concatenating neighboring blocks of the same factor, keeping their spans when merged. Any intervening erased blocks have trivial total word in the free product at the point of erasure, hence trivial image under retraction to $`Q(I)`$. Thus the whole span of a surviving middle syllable, restricted to $`I`$, realizes it. Count just switches in $`I`$ and movements internal to it in those spans as in [the definition of cost](WINDOWS.md#4-interval-costs). Each switch or movement is counted for at most $`W`$ intervals. The charges themselves are determined by the endpoint by free product normal form. This proves the assertion also for the shortest path.

## 2. How many syllables can disappear?

For the actual random word, the middle blocks are exactly the episodes in $`M_R`$. This uses the fact that the pointer cannot jump over the nearest site of the outside intervals. Use also the outside blocks, separating consecutive outside visits by a visit to $`I`$. For any interval there is at most one more outside block than middle blocks. The expected number of intervals touched at any of the three locations is at most $`3(W+C_d\sqrt n)`$. Thus the expected total number of blocks started is at most $`2\mathbb E N_R + 3(W+C_d\sqrt n)`$.

At the start of any block consider its complete value through the next change of factor on the infinite continuation. The chance that it is any **specified** group element, even one chosen from the history up to that start, is at most

```math
                         \beta=2W/R+(3/4)^W.                        \qquad\text{(2)}
```

To see this, look at the particular interval of $`W`$ sites in which this block starts. With probability at least $`1-2W/R`$ it visits all those sites before the factor changes. For either missed endpoint, exit toward the opposite side must precede that endpoint, with probability at most $`W/R`$ by the same line calculation as in [the visit estimates](VISITS.md). This estimate applies also when the block starts in an outside interval. The line returns almost surely, as is seen by sending the opposite barrier to infinity. Each visited site in this interval has a departure by a movement before or at the transition to the other factor.

More explicitly, generate the infinite sequence of movement directions first. It is simple symmetric walk. Before each movement independently take $`K`$ switches at the current site with $`\Pr(K=k)=(1-2/d)^k(2/d)`$, their types independent uniform. This description starts afresh at the block start by the Markov property. Conditional on the moving walk, the parity of the count of one fixed type in such a batch has larger atom $`3/4`$. Indeed its expected sign is

```math
             \mathbb E(1-2/(d-2))^K=1/2.
```

Use a first batch at each of the $`W`$ distinct sites and fix all other batches. The block value prescribes all these parities because the factors retain them. This proves (2).

Process the alternating list of block values by the ordinary stack reduction. Call a block exceptional if it gives the identity, or if it exactly cancels the current top of the same factor. The expected total number of exceptional blocks is at most

```math
  2\beta\big(2\mathbb E N_R+3(W+C_d\sqrt n)\big)+3(W+C_d\sqrt n).     \qquad\text{(3)}
```

For each start use (2) on the infinite continuation for both prescribed values. The last possibly unfinished block per touched interval is charged once more without imposing any condition on its time of completion.

In a nonexceptional step a block may merge with the top without canceling it. Such a step must immediately follow an exceptional step, since any nonexceptional step leaves the top in its own factor and the input alternates. The first step has empty stack. Consequently the number of nontrivial merges is at most the number of exceptional steps. Mark the input block in every exceptional step or merge. Also mark the old top if it was an unmarked single input block and is canceled or merged. At most four times the number of exceptions many input blocks are marked. All unmarked blocks remain as individual syllables with their original value, so chains of cancellations are fully covered.

## 3. Paying for lost costs

A marked middle block can cost at most its visit count $`V`$. The expected sum of squares of these counts over **all** middle blocks is bounded by $`C_d W^2 R^2\mathbb E N_R`$ by [the moment estimate](VISITS.md#1-counting-starts). Apply Cauchy–Schwarz using this bound and four times (3). With $`\mathbb E N_R\le W+C_d\sqrt n+2n/(dR)`$ the resulting loss divided by $`nW`$ has limsup at most $`C_d\sqrt{\beta}`$. Every unmarked middle cost is included in the deterministic charge in Section 1. Taking expectations proves (1). $`\square`$
