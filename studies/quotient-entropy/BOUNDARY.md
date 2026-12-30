# What is retained at infinity

[Setup](LOCAL.md) · [Reading from far away](OBSERVE.md) · [Interval theorem](RANGE.md)

Use a fixed register system of [Section 4](LOCAL.md#4-registers-used-in-the-construction). Write $`X_n`$ for its entire position at increment $`n`$ and $`W`$ for the limiting lamp array. Use $`G_1,G_2,\ldots`$ for the iid original increments in $`F`$. They have finite entropy, since their lengths have finite mean and the number of words of each length grows at most exponentially.

## 1. The entropy is the information in the limiting array

**Lemma.** For every fixed register system,

```math
                       h=\lim_n H(X_n)/n=I(G_1;W).\qquad\text{(1)}
```

This includes the lower-dimensional systems obtained by quotienting the lamp vectors by invariant subspaces. We only need information equality.

Let $`Y_n`$ be the data without the lamps, namely the pointer, counters, integer positions and finite local group elements. Then $`H(Y_n)=o(n)`$. To verify this, record the endpoints of the interval of pointer positions visited, the final pointer and total spelled length $`T_n`$. This costs $`O(\log(n+2))`$ entropy since $`\mathbb E T_n=O(n)`$ and a nonnegative integer of mean $`m`$ has entropy at most $`\log(e(1+m))`$, by comparison with a geometric law. The number of potentially nontrivial anchors and counters is at most a fixed multiple of the width plus one, of expectation $`o(n)`$ by [recurrence and width](LOCAL.md#2-a-line-walk-that-handles-nonsymmetric-increments). The finite local group data cost at most a constant per such anchor. For $`k`$ signed counters with total absolute value at most $`T_n`$, a bound on the number of choices is

```math
                     2^k{T_n+k\choose k}.
```

The expected logarithm is $`o(n)`$ by the upper bound $`k\log(2e(1+T_n/k))`$ and concavity in $`(k,T_n)`$, with cost zero for $`k=0`$. The integer positions are derived from the counters.

We claim

```math
                         H(X_n\mid W)=o(n).\qquad\text{(2)}
```

Here are details, since an infinite collection of unstable positions could otherwise contribute an extra rate. Cut the increments into blocks of fixed length $`m`$ and a last incomplete block. Give the $`Y`$ data at every cut. By the group rule and independent increments, the entropy per complete block is at most $`H(Y_m)`$. Give also the last incomplete word of increments. For the complete blocks choose a finite list of likely words of $`m`$ increments and encode a special symbol for those on the list, the entire word otherwise. For fixed $`m`$ the entropy per block of this extra variable can be made arbitrarily small since $`H(G_1,\ldots,G_m)<\infty`$.

For each block on the finite list the union of all lamp locations that might have been written in the block is a fixed finite list in coordinates of the starting $`Y`$. Indeed all changes to the lamp array are additive and the translation of addresses and action on the added vectors use only $`Y`$. For the blocks whose words are given, their entire contributions can be computed. At lamp locations outside the union of the candidate lists, $`X_n`$ is therefore known. Inside the union use $`W`$, marking exceptions at which the finite-time vector differs from the limiting vector. There are at most $`C_m n`$ candidate slots with the finite list now fixed. The expected number of exceptions, even counting repetitions, is $`o(n)`$. To see this, consider any block starting at time $`i`$ and the whole finite candidate list there, ignoring whether this block is on the likely list. The probability that one of these locations is written after time $`n`$ is bounded by the probability from identity of a write to the fixed list after $`n-i`$ increments. The future from the cut has the original law in the translated coordinates. This probability tends to zero by [finite visits](LOCAL.md#3-local-visits-at-a-fixed-address). Sum the bound over the cuts by Cesàro averaging. A write uses a fixed finite list of local offsets, so the same finite-visit statement counts possible writes even when their value is zero.

Encode an exception bit per candidate slot, padding the list, and a vector for each exception. Subadditivity and concavity of binary entropy bound the mask cost by $`C_m n\,H_2(o(1))=o(n)`$. The additional vector cost is $`o(n)`$ too. Let $`n`$ grow first, then make the extra block-variable entropy small and finally let $`m`$ grow, obtaining (2).

For each $`k`$, conditional on the first $`k`$ increments, the limit $`W`$ is a bijective transformation of the limiting array of the remaining increments. It uses the group position $`X_k`$ alone. The transformation moves the anchors by the pointer, translates the address at each anchor, applies the invertible local linear action, and adds the lamps of the prefix. Thus

```math
          I(X_n;W)=I(G_1,\ldots,G_n;W)=nI(G_1;W)
```

by independence of the future and the mutual information chain rule. This proves (1) using (2). In particular the right side of (1) is approached from below by the information of finite lists of lamp values. For instance restrict $`G_1`$ to a finite partition with small remaining conditional entropy, then use martingale convergence for the conditional probabilities of this partition as the lists exhaust the addresses.

## 2. Initial systems close to the free entropy

We need initial systems of this specific local form, with entropy as close to $`h(F,\mu)`$ as desired. The construction is related to [the global edge-parity argument](PROOF.md). Here both the transient coordinates and the modifications of the finite groups must be local in the pointer.

For each $`R`$ take a finite 2-group image $`\gamma_R:F\to P_R`$ injective on the ball of radius $`R`$. One explicit choice uses the substitutions $`a\mapsto 1+X_a`$ in noncommuting polynomials over $`\mathbb F_2`$ truncated above degree $`2R`$. The group of units with constant term one has order a power of two. In a nonempty reduced word of length at most $`2R`$ collect runs with signed exponents $`m_i\ne0`$. For each run the first nonconstant term has degree $`2^{v_2(|m_i|)}`$ and coefficient one. This follows by factoring out the power of two in the exponent and expanding an odd power, also valid for inverses in the truncated ring. The product of these first terms has degree at most $`2R`$ and a unique contribution since the target monomial has the full number of alternating runs. Skipping a run could only decrease that number. Thus the word has nonidentity image.

Use this finite image for the local group in every register. On positive traversal of $`(x,a)`$ update the finite group coordinate at $`y`$ by right multiplication by $`\gamma_R(a)`$ if $`|y^{-1}x|_D\le R`$, by identity otherwise. As always, use the inverse of the entire update on a negative traversal. Use the lamp vector space with basis $`P_R\times S`$ over $`\mathbb F_2`$, acted on by left translation in $`P_R`$. In the positive update at $`x=y`$ add the basis vector $`(1,a)`$ at address zero in local coordinates. No other positive update writes a lamp at that anchor. The integer update rule always remains that of $`U_y`$. Thus on a positive traversal the actual toggle at $`x`$ records the address and finite group value just **before** the traversal. For a negative traversal it records the values just **after** it, by the inverse rule.

Fix a particular positive tree edge $`(z,za)`$, $`z\in F`$, which may subsequently be traversed in either direction. At anchor $`y=\bar z`$ read the limiting bit at address $`U_y(z)`$ and basis index $`(\gamma_R(z),a)`$. The address $`U_y(z)`$ is computed from the word $`z`$, with no randomness. We claim the bit agrees with the eventual parity of traversal of this tree edge with probability tending to one. Indeed at this anchor, port and prescribed address, there are almost surely only finitely many potential toggles along the common free path by [Section 3 of the setup](LOCAL.md#3-local-visits-at-a-fixed-address). These times are independent of $`R`$ in the coupling. Through the last such traversal, a finite random path, all updates of the finite coordinate at $`y`$ follow the original word once $`R`$ is large enough. Injectivity on the increasing balls then identifies exactly the indicated tree edge among the candidates. This even gives almost sure eventual agreement for each fixed edge along the sequence.

The limiting tree parities through any fixed depth give the prefix of the limiting ray. That ray is the Poisson boundary and its information on the first step is $`h(F,\mu)`$ by the classical results used in [Section 4 of the maximum proof](PROOF.md#4-recovering-prefixes-and-passing-to-entropy). Thus (1), data processing and recovery of all fixed prefixes give

```math
                \lim_{R\to\infty}h(\text{initial system }R,\mu)
                                      =h(F,\mu).\qquad\text{(3)}
```

The construction handles generators projecting to loops and does not assume the support consists of single letters.
