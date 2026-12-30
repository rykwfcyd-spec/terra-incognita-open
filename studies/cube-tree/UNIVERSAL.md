# One map for every list size and every Rényi order

[Entropy statements](PROOF.md) · [Isoperimetry](BOUNDARY.md) · [Scores](SCORES.md)

## 1. A single probability curve

Let $`p_{(1)}\ge p_{(2)}\ge\cdots`$ be the ordered atom masses of the output of an admissible map from $`n`$ fair bits to a fixed regular tree of degree $`d\ge3`$. Put

```math
     A_p(s)=\sum_{r\le e^s}p_{(r)},\qquad
     D_p(s)=-\log(1-A_p(s)),\qquad N=n^{1/3}.
```

These are the success probability of the best list of $`\lfloor e^s\rfloor`$ vertices and the negative log of its error. Take $`-\log 0=+\infty`$. There are positive constants such that for $`1\le s\le c_0 n`$,

* every admissible map satisfies $`D_p(s)\ge c_d(s/N)^{3/2}`$,
* **one** admissible map for each $`n`$ satisfies $`D_p(s)\le C(s/N)^{3/2}`$ throughout this range.

In fact the second map satisfies both

```math
 \begin{aligned}
 A_p(s)&\le C(s/N)^{3/2} &&(1\le s\le N),
 \\ \Pr(I\ge s)&\ge c\exp[-C(s/N)^{3/2}] &&(N\le s\le c_1 n).
 \end{aligned}                                                    \qquad\text{(1)}
```

It achieves all the [Rényi estimates](PROOF.md#1-result), including their additive errors, at once. All assertions are for sufficiently large $`n`$.

For the first bullet and $`1\le s\le N`$, use [the small collection bound](BOUNDARY.md#4-a-small-collection-that-carries-mass) at a sufficiently small constant times $`s`$, and the median atom for bounded $`s`$. This gives $`A_p(s)\ge c_d(s/N)^{3/2}`$. For $`s\ge N`$ all vertices of mass greater than $`e^{-s}`$ fit on the list. Thus $`1-A_p(s)\le\Pr(I\ge s)\le C_d\exp[-c_d(s/N)^{3/2}]`$ by [the upper tail](BOUNDARY.md#3-points-of-very-small-probability). For bounded $`s/N\ge1`$ use monotonicity and the bound at $`N`$.

For the second bullet given (1), use $`-\log(1-z)\le2z`$ while the first bound in (1) is at most $`1/2`$. Above that range take $`u=\max(N,2s)`$. A list can capture at most $`e^{s-u}`$ of the mass on $`\{I\ge u\}`$. For $`c_0`$ sufficiently small this is at most half of the lower bound in (1), since $`C(u/N)^{3/2}=C u\sqrt{u/n}\le u/4`$. The second bullet follows. The rest of the proof constructs (1).

## 2. Choosing a scale

Split the bits into four disjoint groups of even size $`m=2\lfloor n/8\rfloor`$, ignoring any remainder. The first group chooses a scale, two groups will be used repeatedly to choose initial directions, and the last will give rare high information. Put

```math
 k_j=2^j\lceil N\rceil,\qquad b_j=\lceil A\sqrt m\,2^{3j/4}\rceil .
```

Take a fixed large $`A`$. Let $`J`$ be the largest $`j\ge0`$ with $`b_{j+1}\le m/4`$ and $`k_j\le c_* m`$, where $`c_*>0`$ is admissible in [the rare leaf estimate](SCORES.md#2-rare-deep-outputs). Thus $`k_J\asymp n`$. For the weight of the first group minus $`m/2`$, denoted by $`U`$, use the dividing levels $`b_1,\ldots,b_J`$. Choose index $`j`$ equal to the number of these levels at most $`U`$. Let $`R`$ be the distance of $`U`$ to the nearest dividing level. A change of index in one bit flip requires $`R=0`$ at one endpoint.

Here are the needed estimates. Write $`g_j=C\exp(-c2^{3j/2})`$.

```math
 \begin{aligned}
 \Pr(\text{index }j)&\le g_j,
 \\ \Pr(\text{index }j,\ R\le h)&\le g_j(h+1)/\sqrt n
                                      &&(0\le h\le 10N),
 \\ \Pr(\text{index }j,\ R\ge 5 k_j)&\ge c\exp(-C2^{3j/2}).
 \end{aligned}                                                     \qquad\text{(2)}
```

The first uses Hoeffding and the second the binomial mass bound $`C m^{-1/2}\exp(-c u^2/m)`$ at $`u`$ from the middle. Only the adjacent dividing levels matter. For the last use the interval from $`b_j`$ to $`b_{j+1}`$, also for the two end indices, keeping its middle third. Its width is at least $`c A\sqrt m\,2^{3j/4}`$ before taking the third, and exceeds $`15 k_j`$ for large enough $`A`$. Indeed $`2^j\le m/N`$ and $`N^{3/4}m^{-1/4}`$ is bounded. Sum at least $`\lfloor\sqrt m\rfloor`$ terms and apply Stirling's lower bound within $`m/4`$ of the middle. This proves (2).

## 3. Assigning an address

For each $`j`$ first write the $`j+1`$ bits $`1^j0`$. After this label use blocks of lengths

```math
               l_i=2^i\le B_j=\eta N 2^{-6j},\qquad i=0,1,\ldots,
```

where $`\eta`$ is a small positive absolute constant. Write $`t_i=2^i-1`$ for the length preceding block $`i`$ after the label. Let $`T_j`$ be the total length of these blocks, zero if none occur. Thus $`T_j\le2 B_j`$. For each block use the winner $`W_i`$ in [the small-gap estimate (2)](SCORES.md#3-competitions-with-a-small-chance-of-a-close-finish), with gap $`G_i`$. Use the **same** second group of $`m`$ bits for every even block, and the same third group for every odd block. These fixed competitions can also be shared between indices $`j`$.

Finally use a score map with $`k_j`$ address bits on the fourth group as in [the rare leaf construction](SCORES.md#2-rare-deep-outputs). Denote its output length by $`V_j`$. Concatenate its output to the label and winners. Return the prefix of length

```math
 L=\min\left(R,\ j+1+T_j+V_j,\;
       \min_{i:\,l_i\le B_j}\{j+1+t_i+\lfloor G_i/2\rfloor\}\right).          \qquad\text{(3)}
```

An empty minimum is infinite. At an index change both outputs are within one edge of each other by the cap $`R`$. Within an index the length changes by at most one. Even if several winners change, use the **first** such block. Through the preceding blocks the two addresses agree. If both outputs continue into the changed block their excess lengths above its start sum to at most one, by the sum of the two gaps. Otherwise the shorter address is a prefix of the longer. The final score map has the same property at a winner change. This proves the edge constraint.

To reach the full length $`j+1+T_j+k_j\le5k_j`$, it suffices to have the last event of (2), reach a leaf of the final competition, and have every initial gap greater than $`10 k_j`$. By the gap estimate, the probability that some initial gap fails is at most

```math
  \frac C{\sqrt n}\sum_{l_i\le B_j}
       l_i^{3/2}(1+10 k_j/l_i)^{5/4}
  \le \frac{C k_j^{5/4} B_j^{1/4}}{\sqrt n}
  \le C'\eta^{1/4}2^{-j/4}\le1/2.
```

Fix $`\eta`$ accordingly. These three events are independent. Thus full length has probability at least $`c\exp(-C2^{3j/2})`$. Any particular full address has probability at most $`2^{-k_j}`$ by the threshold on the last competition. The label excludes contributions from other indices, since every truncated label consists of ones only. Choose the least $`j`$ with $`k_j\log 2\ge s`$. This proves the second estimate of (1) up to $`s=c_1 n`$ for some $`c_1>0`$.

## 4. The most likely vertices

Take an arbitrary list of at most $`e^s`$ vertices, $`1\le s\le N`$. We bound its mass separately according to where (3) stops.

**Within the label.** For $`L<j+1`$ the constraint must come from $`R`$. By (2) the sum of the probabilities is at most $`C\sum_j g_j(j+1)/\sqrt n=O(n^{-1/2})`$.

**Within the initial blocks.** Fix $`j`$ and one included $`i`$, and consider

```math
             t_i\le L-(j+1)\lt t_{i+1}.
```

This requires $`R<j+1+2l_i`$ or some $`G_r\le4l_i`$ with $`r\le i`$. By (2), independence of the index from all competitions, and the gap bound, the mass of this event at this index is at most

```math
 \frac{C g_j}{\sqrt n}
 \left(j+1+2l_i+
       \sum_{r\le i}l_r^{3/2}(1+4 l_i/l_r)^{5/4}\right)
 \le \frac{C' g_j(j+1) l_i^{3/2}}{\sqrt n}.                       \qquad\text{(4)}
```

For each **specified** output vertex multiply the bound on the right by $`C e^{-c l_i}`$. Indeed, for $`i\ge2`$ the vertex specifies the winners of both blocks $`i-1,i-2`$. For each witness $`r`$ choose the one of opposite parity to $`r`$. Its input bits are independent of the witness, and either block works for the $`R`$ event. For $`i=0,1`$ enlarge the constant.

Thus the contribution of the list from these stops is at most

```math
          \frac C{\sqrt n}\sum_{i\ge0} l_i^{3/2}
                         \min(1,e^{s-c l_i})
                    \le C' s^{3/2}/\sqrt n.
```

Here we summed over $`j`$ and split the dyadic sum at $`2s/c`$.

**After the initial blocks.** If the output includes all the initial blocks, it specifies the last such winner of length greater than $`B_j/2`$ when $`B_j\ge1`$. Thus the list captures at most

```math
       C\sum_{j\le J}g_j\min(1,e^{s-c B_j})
            \le C'\sum_{j\le J}g_j(s/B_j)^{3/2}
            \le C''(s/N)^{3/2}.
```

The first inequality also holds for $`B_j<1`$ by the trivial mass bound, taking $`c\le1`$. The second uses $`s\ge1`$, and the third uses $`\sum_j g_j 2^{9j}<\infty`$. This completes (1).

## 5. A simultaneous consequence

For orders at most $`1+1/N`$ the proof of [the entropy bounds](PROOF.md) uses only the second part of (1) for achievability, with constants adjusted for the range of $`s`$. For $`1/N\le\lambda\le1`$, (1) implies

```math
     \sum_r p_{(r)}^{1+\lambda}\le
                      C(\lambda^{-3/2}/\sqrt n)^{1+\lambda}.
```

Indeed the first few ranks contribute at most $`C n^{-(1+\lambda)/2}`$. For $`e^u<r\le e^{2u}`$ with $`u=1,2,4,\ldots`$, the total mass is at most $`C u^{3/2}/\sqrt n`$ even if $`2u>N`$, and each mass is at most this times $`e^{-u}`$. Multiply the total by the individual bound to power $`\lambda`$ and sum. Splitting the dyadic series at $`1/\lambda`$ gives the displayed bound uniformly. When $`\lambda N`$ is bounded the second part of (1) again gives the strictly positive lower bound on the entropy in units of $`N`$. Orders above two follow from the sum of squares as before. $`\square`$

This construction needs no distribution on the order and no choice between rival lists. All the random choices of candidate strings are fixed before sampling the bits. The result concerns existence. Evaluating a map by enumerating all its candidates can take exponential time.
