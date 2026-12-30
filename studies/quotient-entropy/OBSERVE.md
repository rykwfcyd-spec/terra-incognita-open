# Reading a register from far away, one bit at a time

[Interval theorem](RANGE.md) · [Register definition](LOCAL.md) · [Limiting information](BOUNDARY.md)

## 1. The interpolation step

Fix a register system $`A`$ with quotient entropy $`h_A`$. For any prescribed finite diameter $`b`$ and any $`\epsilon>0`$, we construct a finite sequence of new register systems

```math
                          B_0,B_1,\ldots,B_m
```

with the following properties.

1. Every word trivial in $`A`$ whose spelled pointer range has diameter at most $`b`$ is trivial in every $`B_i`$. This includes words of unbounded length.
2. $`B_i`$ is a quotient of $`B_{i+1}`$, $`h_{B_0}=0`$, and $`0\le h_{B_{i+1}}-h_{B_i}<\epsilon`$.
3. $`h_{B_m}\ge h_A-\epsilon`$.

The systems need not be quotients of $`A`$ on arbitrary words. The first property is what passes upper bounds to the limit.

## 2. The new registers

Write $`l_{v,a}\in L`$ for the old local rules, supported within a ball of radius $`b_0`$ in $`D`$, including every port affecting the address. Fix a finite 2-group homomorphic image $`\gamma:L\to P`$, to be chosen arbitrarily large later. In a new register at $`y`$ keep the same address $`U_y`$ and the finite group element $`\gamma`$ of the entire old register at $`y`$. This is done simply by applying $`\gamma(l_{v,a})`$ in the finite coordinate. The actual old register is never included directly.

Choose $`w\in D`$ of length $`l>b+b_0+3`$. At the remote positive port $`(yw,a_1)`$ add the basis vector $`\mathbf e_1`$ of the vector space $`\mathbb F_2[P]`$ at local address zero, and set every other positive lamp update at $`y`$ to zero. The finite group acts by left translation of its basis. This means that a remote traversal toggles the basis vector indexed by the **current finite image of the old register**, at address $`U_y`$. Neither the address nor the image changes during this traversal, so the same description holds in reverse. We call this the full new system. It is again of exactly the form in [Section 4 of the setup](LOCAL.md#4-registers-used-in-the-construction).

For property 1, suppose a word is trivial in $`A`$. Its pointer and counters are trivial, and the finite images end at identity. If its range has diameter at most $`b`$ and it uses the remote port of $`y`$, it never updates the old register or address there. Every toggle at this anchor is therefore at the same location and has the same value. Its net effect is zero since the signed port counter at $`(yw,a_1)`$ vanishes. The same argument works in all the vector quotients below.

## 3. A uniform cost for adding one bit

Over $`\mathbb F_2`$ a finite 2-group acting linearly on a nonzero finite vector space has a fixed nonzero vector. Indeed the number of nonzero vectors is odd and the orbit sizes are powers of two. Take its span and repeat on the quotient. Thus $`\mathbb F_2[P]`$ has a full invariant flag. Take the successive quotients by the subspaces of this flag in **decreasing** order of the removed subspace, from dimension zero of the visible vector space to the full visible space of dimension $`m=|P|`$. These are $`B_0,\ldots,B_m`$. Each refinement needs just one more bit per possibly written address, even if the coarser vector there is zero. All projected lamps still have the same address shifts and compatible linear actions. The zero layer has entropy rate zero by [the nonlamp estimate](BOUNDARY.md#1-the-entropy-is-the-information-in-the-limiting-array).

We must pay for the addresses themselves, since even the location of a canceled write might have been lost by projection. At each anchor list in order the addresses at the remote traversals, compressing consecutive repeats in that list to one. Let $`K_n`$ be the total length of all these lists through $`n`$ increments. Uniformly in the finite group and in the refinement index,

```math
                \lim_{l\to\infty}\limsup_{n\to\infty}
                                    \mathbb E K_n/n=0.\qquad\text{(1)}
```

Indeed the first entry per anchor costs at most the number of visited pointer sites, of mean $`o(n)`$ by [the line estimate](LOCAL.md#2-a-line-walk-that-handles-nonsymmetric-increments). For any subsequent change, consider the gap from the **previous** occurrence of the same port. Between occurrences the pointer must reach one of the ports updating the address at this anchor. Thus, starting at the previous occurrence, the pointer travels at least $`l-C`$ away from the starting port before the next occurrence, for a constant independent of $`l`$.

To bound the number of such gaps, attach to each letter using a port of type $`a_1`$ in one independent increment the indicator that its next use of that same port along the continued infinite path exists and that the intervening displacement reaches $`l-C`$. Allow either orientation. This sum has the same law at every increment, by translating the pointer at its start to the identity. On the common infinite path the sum tends to zero as $`l`$ grows since each existing next use is at a finite time. It is bounded by the spelled length of that single increment, which is integrable. Summing expectations and using dominated convergence proves (1). No higher moment or uniform bound on the length of an increment is used.

To reconstruct a finer endpoint from the coarser one, record the interval of pointer visits, the total spelled length $`T_n`$ and $`K_n`$. This costs $`O(\log(n+2))`$ entropy. The possible anchors are known by translating the visited sites on the right by $`w^{-1}`$. Their number has mean $`o(n)`$. Give their individual list lengths, at cost at most one bit per anchor plus $`K_n`$ bits by unary encoding. Starting with zero in every list, the total absolute variation of the three integer components is at most $`3T_n`$ by the address rule. Thus the ordered differences admit at most

```math
                     2^{3K_n}{3T_n+3K_n\choose 3K_n}
```

choices. Finally give one bit per list entry, choosing the finer value within its fiber over the coarser one, using any fixed section. This works for repeated nonconsecutive addresses as well. Untouched lamps are zero in both systems. By the same concavity bound as in [the nonlamp estimate](BOUNDARY.md#1-the-entropy-is-the-information-in-the-limiting-array), the expected log cost divided by $`n`$ tends to zero in the order of (1). Since the conditional entropy of the finer endpoint given the coarser one bounds the entropy increase, this proves property 2 for all sufficiently large $`l`$. Crucially, $`l`$ can be chosen **before** the size of $`P`$.

## 4. There is a surviving remote observation

For each fixed anchor $`y`$ and fixed sufficiently distant $`w`$, almost surely there is an address at which the total number of remote traversals, in either orientation, is **odd**. The counts here are taken over the entire infinite walk, at the current $`U_y`$ for each traversal. They are finite at each address by [the local visit lemma](LOCAL.md#3-local-visits-at-a-fixed-address).

To see the odd count, use lazy blocks of a common length supporting the loops in that lemma and also representations of identity and of $`a_1^2`$. At a block starting at pointer $`x=yw`$ there is fixed positive probability of selecting a fair mixture of these last two prescribed increment sequences. This can be realized by splitting off twice the smaller of their probabilities, or any smaller positive mass. On this choice both sequences end at the same pointer. They have identical effect on $`U_y`$ and their remote parities differ by one at the current address.

Here we use the group rule, including for a sequence of increments that spells the prescribed word only after cancellations. Opposite traversals cancel at the same address since the remote edge itself does not change the address. Hence for counting parity each chosen block can be replaced by the empty word or $`a_1 a_1`$. In the latter word just the first positive port is the one being counted. This remains true if consecutive blocks meet at the same pointer.

The block pointer visits $`x`$ infinitely often, and infinitely many such independent mixture choices occur there almost surely. For example at successive visits the conditional chance of choosing this component is constant and positive. Reveal the choices of component and all other block data, leaving the fair coins of these chosen blocks at $`x`$ unrevealed. The pointer at block boundaries, the selected addresses, and the contributions to the parity array from all other blocks are then determined. The choices at $`x`$ cannot change a subsequent starting address at $`y`$. Infinitely many distinct addresses receive such coins, because at a fixed address only finitely many visits to $`x`$ occur almost surely. For this last statement one can apply the cycle proof of [Section 3](LOCAL.md#3-local-visits-at-a-fixed-address) to block starts at $`x`$ directly, with expected count one per cycle, including blocks of zero spelled length. The parity at each selected address thus includes its own nonempty finite set of independent fair coins. The probability they all give even total counts is zero. Removing lazy holds does not change the parity array.

## 5. Reading the earlier limiting array

Fix a finite list of bits of the old limiting array, at a finite list of anchors. For any prescribed error probability we can recover them jointly from the new limiting array with that error if $`l`$ is sufficiently large and the finite image is then sufficiently large. This is an approximation in the same walk, with the following order of choices.

First take a deterministic increment time $`N`$ by which all the designated old bits have stabilized with high probability, including at intermediate letters thereafter. This is possible by [local transience](LOCAL.md#3-local-visits-at-a-fixed-address). Then take $`l`$ so large that no remote port for these anchors has been visited through $`N`$ with high probability, and so that property 2 already holds. Only the finiteness of the first $`N`$ spells is needed for the former assertion.

Now keep this $`l`$ fixed. By Section 4 choose a **finite** address box that contains at least one address with odd total count for every designated anchor, with high probability. By finite visits, choose $`N'>N`$ so large that all relevant remote traversals at addresses in that box are finished by $`N'`$ with high probability. Finally choose a finite set of old local group elements containing the values at the designated anchors through $`N'`$ with high probability. Such a set exists since we have almost surely only a finite list of elements in a countable group. By [residual finiteness at the prime two](LOCAL.md#4-registers-used-in-the-construction), take $`\gamma`$ injective on this finite set. The errors at each choice can be made arbitrarily small.

In the full new limiting array the sum over basis coordinates modulo two tests oddness of the count at an address. For each anchor take the first odd address in the box in a fixed order. On the simultaneous good event, every contributing old state there is in the finite set, and every such state has the **same desired old bit**. Apply the linear functional sending the basis vector at the finite image of a state in that set to its desired bit, and all unused basis vectors to zero. The result is the desired bit, since its multiplicity is odd. Repeat for all desired bits. No unique observation time, absence of other writes or knowledge of the order of updates is required.

By [the information identity](BOUNDARY.md#1-the-entropy-is-the-information-in-the-limiting-array), choose a finite list whose mutual information with the first increment is at least $`h_A-\epsilon/2`$. The conditional entropy of this finite list given the new limiting array is at most the binary entropy of the joint decoding error plus that error times the log of the list alphabet size. Make it less than $`\epsilon/2`$. This proves property 3 and the interpolation step. $`\square`$
