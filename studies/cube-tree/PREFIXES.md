# Keeping the likely atoms small

[Main theorem](PROOF.md) · [One competition](SCORES.md) · [Central mass bound](BOUNDARY.md#4-a-small-collection-that-carries-mass)

## 1. Construction

Fix $`n^{-1/3}\le\lambda\le1`$ and set

```math
 k_0=\lceil1/\lambda\rceil,\qquad M=k_0^{3/2}/\sqrt n .
```

We construct an allowed map with

```math
                      \sum_v p(v)^{1+\lambda}\le C M^{1+\lambda}.   \qquad\text{(1)}
```

As $`k_0\le2/\lambda`$ this is the estimate used in [the proof](PROOF.md#3-from-the-lower-information-tail-to-24). If $`M`$ exceeds a fixed small constant, the trivial bound one suffices. Suppose it is smaller.

Take blocks of output lengths $`k_i=2^i k_0`$ for $`0\le i\le J`$, ending at the first $`J`$ with

```math
                          2^J\ge A\log(e/M).
```

Here $`A`$ is a sufficiently large fixed constant. Give block $`i`$ a disjoint set of $`m_i=\lfloor n/2^{i+1}\rfloor`$ input bits. For all sufficiently large $`n`$ we have $`k_i\le c_0 m_i`$ simultaneously, since $`k_0\le 2n^{1/3}`$ and $`2^J=O_A(\log n)`$. In each block take the deterministic book of [the gap estimate (2)](SCORES.md#3-competitions-with-a-small-chance-of-a-close-finish), with winning address $`W_i`$ and gap $`G_i`$. These competitions are independent.

Concatenate the addresses in order. Put $`t_i=\sum_{j<i} k_j=k_i-k_0`$. Return the prefix with length

```math
        L=\min\big\{t_{J+1},\ \min_{0\le i\le J}
                                  (t_i+\lfloor G_i/2\rfloor)\big\}.
```

In particular a large gap in an early block can protect later bits, and a later block cannot shorten the prefix within an earlier one. If one bit changes in block $`i`$, the length changes by at most one. Unless its winner changes, this suffices. If it changes, both outputs share at least the earlier blocks up to the shorter of their lengths. If both lengths are at least $`t_i`$, the sum of their excesses over $`t_i`$ is at most one because the two gaps sum to at most two. Otherwise the distance is just the length difference. This proves admissibility.

## 2. Cost of an early stop

Write $`E_i=\{t_i\le L<t_{i+1}\}`$. On this event at least one $`j\le i`$ has

```math
                       G_j\le 2t_{i+1}\le4 k_i .
```

By the gap bound and $`m_j\ge c n2^{-j}`$, each such event has probability at most

```math
       C k_j\sqrt{k_j/m_j}(1+4k_i/k_j)^2\le C M\,2^{2i}.
```

Consequently $`\Pr(E_i)\le C M 2^{3i}`$.

In addition, an individual vertex $`v`$ of depth in this interval has

```math
                            p(v)\le C M 2^{3i} e^{-c k_i}
                                  \qquad(i\ge2).                  \qquad\text{(2)}
```

Indeed its address specifies both complete winners in blocks $`i-2`$ and $`i-1`$. For each possible witness $`j`$ of a small gap use whichever of those two blocks differs from $`j`$. Its probability of the specified winner is at most $`Ce^{-c k_i}`$ independently of that witness event. Sum over $`j\le i`$. For $`i=0,1`$ use just the bound on the event probability.

Multiply the largest atom in each interval to power $`\lambda`$ by the mass of that interval. The contributions of $`i=0,1`$ sum to at most $`C M^{1+\lambda}`$. By (2) the remaining early stops contribute at most

```math
                        C M^{1+\lambda}\sum_{i\ge2}
                              2^{6i}\exp(-c 2^i)
                      \le C' M^{1+\lambda}
```

since $`\lambda k_0\ge1`$. For an output at maximum depth the last winner is specified, so the total contribution there is at most $`C\exp(-c\lambda k_J)\le C M^{1+\lambda}`$ by the choice of $`A`$. This proves (1). $`\square`$

The two earlier winners in (2) avoid any assumption of independence between a close finish and the winning address of that same competition. A single competition that uses enough candidates to make individual winners rare would incur a larger close-finish cost at the root.
