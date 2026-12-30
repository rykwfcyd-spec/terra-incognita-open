# Full normal entropy spectrum for virtually free groups

[Free-group proof](RANGE.md) · [Relative information](RELATIVE.md) · [Common pointer](POINTER.md) · [Simultaneous construction](FAMILY.md)

## 1. Statement

Let $`\Pi`$ be a finitely generated virtually free group. Let $`\mu`$ be **any** probability measure with finite first word moment on $`\Pi`$. Neither symmetry nor a generation hypothesis is required. For each quotient $`Q`$ use the pushed-forward measure and the entropy rate $`h_Q`$ of the position of that walk.

**Theorem.** The normal spectrum is full,

```math
                      \{h_{\Pi/N}:N\triangleleft\Pi\}=[0,h_\Pi].
```

Every value strictly below $`h_\Pi`$ can be obtained on an elementary amenable quotient. More generally, for any fixed marked quotient $`\Gamma`$ and any $`h_\Gamma\le t< h_\Pi`$ there is a marked quotient $`Q`$ of $`\Pi`$ with $`h_Q=t`$ admitting a marked surjection onto $`\Gamma`$ with elementary amenable kernel. In particular this preserves the spectral radius for every symmetric step law by [the norm comparison](RELATIVE.md#4-why-the-spectral-radius-stays-fixed).

This proves [Ron-George and Yadin, Conjecture 1.3](https://arxiv.org/pdf/2106.10172#page=3), which asks for the normal spectrum for symmetric laws of finite support. That paper proves results for the broader class of ergodic invariant random subgroups. The distinction is essential here. We must produce one subgroup normal in $`\Pi`$, even if the walk is confined to a smaller subgroup.

## 2. The induced walk, including its time scale

Write $`H`$ for the subgroup generated as a group by the support. If it is virtually cyclic then $`h_\Pi=0`$. Indeed $`H`$ has a cyclic subgroup of finite index, the intrinsic and ambient lengths are comparable up to multiplicative and additive constants on $`H`$, and balls in $`H`$ have linear growth or are bounded. For the length assertion take a finite-index free subgroup of $`\Pi`$. On this subgroup the comparison follows by rewriting a word using finitely many coset representatives, and powers of a nonidentity element of a free group grow linearly in length by cyclic reduction. Pass to the finite-index cyclic subgroup of $`H`$ lying there, and use finitely many coset representatives in $`H`$. Thus the entropy of the length and the conditional entropy of the position given the length are both $`O(\log(n+2))`$ by the first moment. This case is settled. From now on take $`H`$ not virtually cyclic.

Use [the pointer construction](POINTER.md) to choose a normal finite-index free subgroup $`M\le\Pi`$ and $`p:M\to D`$. Cut the original walk at successive positive returns to $`M`$, starting at identity. Write $`\tau_j`$ for the time of the $`j`$-th return, $`a=\mathbb E\tau_1`$, and $`\nu`$ for the law on $`M`$ of the product up to the first return. On the finite image of $`H`$ in $`\Pi/M`$ the walk is irreducible because the image is finite and the steps generate it as a group. Thus $`1\le a<\infty`$ and the interreturn lengths have exponential tails, by a bounded positive chance of return in bounded time from any site. The return products are iid with law $`\nu`$ by independence at the cuts. They have finite mean length in $`M`$, by the finite-index comparison and summation of the original expected step lengths up to the stopping time. Their support generates $`H\cap M`$ as a group. Indeed the [positive-loop lemma](POINTER.md#3-directed-loops-suffice) applied to the finite image generates $`H\cap M`$ by allowed closed paths, each of which splits into first returns.

For any fixed homomorphic image $`Q`$ of $`\Pi`$ write $`h_Q^{\rm ind}`$ for the rate per return using $`\nu`$ and the restriction of that homomorphism to $`M`$. We have

```math
                              h_Q^{\rm ind}=a h_Q.\qquad\text{(1)}
```

Related induced entropy formulas are classical, see [Hartman, Lima and Tamuz, p. 2](https://arxiv.org/pdf/1204.5414#page=2). A direct comparison works even when returns are defined before taking a quotient. Set $`n_j=\lfloor aj\rfloor`$. The mean absolute difference $`\mathbb E|\tau_j-n_j|`$ is $`o(j)`$ by the iid return lengths. The event that step $`i`$ lies in the gap between the two times, excluding the earlier endpoint and including the later, is measurable before that step. Thus the expected sum of spelled lengths in the gap is $`o(j)`$. Its product as an element of $`\Pi`$ has entropy $`o(j)`$ by the first-moment length bound and at most exponential growth. This product and one bit for the order of times transform either projected endpoint to the other. Their entropies differ by $`o(j)`$, proving (1).

## 3. Keeping normality under every conjugation

Choose representatives $`g_i`$ for $`\Pi/M`$ including identity. Write $`\alpha_i(x)=g_i x g_i^{-1}`$ for the induced automorphisms of $`M`$. The step laws $`\nu_i=(\alpha_i)_*\nu`$ have finite mean length and generate the subgroups $`H_{g_i}`$ of [the pointer proof](POINTER.md). The two hypotheses of [the simultaneous register construction](FAMILY.md#1-hypotheses-and-purpose) follow from that proof, including its positive-loop conclusion.

For a common register homomorphism $`A`$ on $`M`$ put

```math
          R(A)=\bigcap_i\alpha_i^{-1}(\ker A),\qquad
          Q(A)=\Pi/(\ker(\Pi\to\Gamma)\cap R(A)).
```

Here $`R(A)`$ is normal in $`\Pi`$. It is the intersection of all conjugates of a subgroup normal in $`M`$, since inner conjugations in $`M`$ preserve that subgroup. For an $`M`$-word, its position in $`Q(A)`$ is equivalent to the tuple

```math
                         \bigl(Y,(A(\alpha_i(x)))_i\bigr),\qquad\text{(2)}
```

where $`Y`$ is its position in $`\Gamma`$. This is a simultaneous record of the **same** induced walk, not an independent choice of the index $`i`$. Denote the rate of (2) per return by $`f(A)`$. Equation (1) gives $`f(A)=a h_{Q(A)}`$.

The initial common systems of [Section 4 of the construction](FAMILY.md#4-initial-systems) have $`f(A)`$ approaching $`a h_\Pi`$, since the identity component alone approaches the entropy of the whole induced walk. For each later common system $`A`$, any finite cutoff $`b`$ and any $`\epsilon>0`$, there are finitely many new systems $`B_0,\ldots,B_m`$ such that

- $`f(B_0)=a h_\Gamma`$ and $`0\le f(B_{k+1})-f(B_k)<\epsilon`$,
- $`f(B_m)\ge f(A)-\epsilon`$,
- every relation in $`A`$ of pointer diameter at most $`b`$ persists in every $`B_k`$.

Indeed use [the simultaneous interpolation](FAMILY.md#5-the-cost-and-the-preservation-of-relations) with per-component cost strictly below $`\epsilon`$ divided by the number of representatives. The conditional entropy of the whole refinement at any time is at most the sum of the individual conditional costs. The zero layer has zero extra rate in every component. To reach the top value use [the joint information identity](RELATIVE.md#2-a-joint-information-identity) with the tail in $`\Gamma`$ and all the limiting arrays of (2). Choose a joint finite list with sufficiently large information. Recover it with arbitrarily small joint error by [the simultaneous readout](FAMILY.md#6-an-odd-readout-for-each-anchor). This proves all three assertions.

## 4. The limiting normal subgroup in the ambient group

Suppose $`h_\Gamma< t< h_\Pi`$. Apply the construction of [the interval proof](RANGE.md#3-preserving-an-upper-bound-at-a-finite-time) to the induced walk on $`M`$ and the tuples (2) with target $`at`$. For precision, take an initial $`A_1`$ with $`f(A_1)>at`$. At stage $`j`$ choose a finite time and a finite set of $`M`$-endpoints so that the entropy per return of (2) at this time is at most $`f(A_j)+2^{-j}`$ and the entropy per return of the tail variable outside the finite set is at most $`2^{-j}`$. Choose $`b_j`$ nondecreasing and at least $`j`$, including the diameters of the pointer paths of

```math
                             \alpha_i(u^{-1}v)
```

for **every** pair of endpoints in the finite set and every representative $`i`$. Then each identification by the tuple at this stage persists under all later interpolations. Choose a tolerance less than both $`2^{-j}`$ and $`(f(A_j)-at)/2`$, and take the first new layer strictly above $`at`$ for $`A_{j+1}`$. Thus $`f(A_j)`$ converges to $`at`$ from above.

The individual register kernels on $`M`$ stabilize on every fixed word by the increasing diameter cutoffs. Let $`K`$ be their eventual kernel. The limiting tuple therefore has ambient kernel

```math
               N=\ker(\Pi\to\Gamma)\ \cap\ \bigcap_i\alpha_i^{-1}K ,
```

a normal subgroup of $`\Pi`$ contained in $`M`$. Indeed on each fixed $`M`$-word there are only finitely many conjugates to test and the fixed component is unchanged. Its entropy per return is at least $`at`$ by finite-time convergence of the entropy of the tuples, as in [Section 4 of the interval proof](RANGE.md#4-one-limiting-normal-subgroup). It is at most $`f(A_j)+2^{1-j}`$ for every $`j`$ by the preserved finite sets, so equals $`at`$. By (1) the quotient $`Q=\Pi/N`$ has $`h_Q=t`$.

The limit $`M/K`$ is elementary amenable by [the bounded-range subgroup argument](RANGE.md#5-the-nature-of-the-limiting-group), which uses only that words with identity pointer concatenate without enlarging the union of their ranges. The new addresses are still functions of the signed counters. Consequently $`M/\bigcap_i\alpha_i^{-1}K`$ embeds in a finite product of elementary amenable groups. Its finite extension $`\Pi/\bigcap_i\alpha_i^{-1}K`$ is elementary amenable, and the kernel of $`Q\to\Gamma`$ embeds there. This proves the relative assertion. Take $`\Gamma`$ itself for $`t=h_\Gamma`$, the trivial $`\Gamma`$ for the whole interval below $`h_\Pi`$, and $`\Pi`$ for the maximum. No quotient can increase the entropy. $`\square`$
