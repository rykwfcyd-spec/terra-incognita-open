# Estimates for the visits

[Groups and costs](WINDOWS.md) · [Lower bound](LOWER.md) · [Upper bound](UPPER.md) · [Range theorem](PROOF.md)

Constants $`C_d`$ may vary and depend only on $`d`$. The limits in time always keep $`W,R`$ and the systems fixed. The pointer moves in either direction with probability $`1/d`$ each and holds otherwise. All walks can be continued indefinitely by fresh independent letters.

## 1. Counting starts

Write $`N_R`$ for the total number of episodes started before time $`n`$, over all intervals of $`W`$ sites. Then

```math
 \mathbb E N_R\le W+C_d\sqrt n + 2n/(dR).                          \qquad\text{(1)}
```

There are at most $`W`$ plus the range width many first visits. The expected width is $`O_d(\sqrt n)`$ by the martingale maximal inequality. Every further episode requires an earlier departure through an endpoint which reaches distance $`R`$ before reentering. At each letter start there are two possible interval ends with specified outward move. Each move has probability $`1/d`$, followed by success probability $`1/R`$ by gambler's ruin. The latter formula follows by stopping the coordinate martingale at 0 or $`R`$ from 1, and exit occurs almost surely by considering disjoint blocks of $`R`$ steps. Counting even the successes completed after the horizon gives (1).

For the number $`V`$ of visits to $`I`$ in a single episode, uniformly conditional on its start,

```math
                 \mathbb E[V^2\mid\text{start}]\le C_d W^2 R^2.      \qquad\text{(2)}
```

For each site of $`I`$ there is probability at least $`1/(d(R+W))`$ at each visit to exit before another visit to that site. Take one specified move to the right and use the same exit calculation. The number of visits is bounded in tail by a geometric variable. Sum the squares using Cauchy–Schwarz. The bound holds also for the untruncated episode. Summation of (2) over starts uses only information up to each start to decide whether to count it.

## 2. Moving the threshold

For any $`P`$, any $`R\ge 5W`$ and any integer $`0\le a\le R/2`$,

```math
 \limsup_n |M_{R+a}(P,n)-M_R(P,n)|\le C_d \sqrt{a/R}.               \qquad\text{(3)}
```

A lost separation occurs when a departure reaches distance $`R`$ and returns before reaching $`R+a`$. After first reaching $`R`$ the conditional probability of this return is $`a/(R+a)`$. Thus the expected number of lost separations over all intervals is at most $`2na/(dR(R+a))`$. A changed group of $`k\ge2`$ old episodes accounts for $`k-1`$ lost separations. At most twice the number of lost separations many old episodes are affected. The two costs on any such group are bounded by the same sum of old visit counts. This uses the visit bound in [Section 4](WINDOWS.md#4-interval-costs) also on the merged portion. Cauchy–Schwarz over the probability space and episode indices now bounds the expected change before division by $`nW`$ by

```math
 \left(\frac{4na}{dR(R+a)}\, C_d W^2 R^2 \mathbb E N_R\right)^{1/2}.
```

This proves (3). It does not require monotonicity of costs with free starting and ending points.

## 3. Finite and infinite records

Given fixed $`W,R`$ and any $`\epsilon>0`$, one can take $`Q`$ sufficiently faithful that

```math
                  \limsup_n |M_R(A,n)-M_R(Q,n)|<\epsilon.          \qquad\text{(4)}
```

An episode with $`V\le K`$ has the same cost when the replacement is injective on the length-$`K`$ switch ball in each interval. A cheaper path would use at most $`K`$ switches. Otherwise the loss is at most $`V\le V^2/K`$. Equations (1) and (2) bound the limsup by $`C_d WR/K`$. Choose $`K`$ first and then take the finite images.

For fixed finite replacement $`Q`$ and fixed $`W`$,

```math
                     \lim_{R\to\infty}\limsup_n M_R(Q,n)=0.         \qquad\text{(5)}
```

Indeed the cost in a single interval is bounded by a constant depending on the finite marked group $`Q(I)`$ and the interval. This constant is uniform over translates, so (1) applies. The order of choices in (4) and (5) will allow the same finite group to be used as the threshold varies.
