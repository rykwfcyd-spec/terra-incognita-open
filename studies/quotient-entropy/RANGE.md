# Every entropy between zero and the free entropy

[Setup](LOCAL.md) · [Information lemma](BOUNDARY.md) · [Interpolation step](OBSERVE.md) · [Earlier maximum argument](PROOF.md)

## 1. Statement

Let $`F`$ be a free group on $`2\le d<\infty`$ letters and let $`\mu`$ be any probability measure on $`F`$ generating it as a semigroup, with finite first word moment. For a marked quotient $`G`$ use the image of this **same** measure and put

```math
                 h_G=\lim_n H(X_n^G)/n=\inf_{n\ge1}H(X_n^G)/n,
```

where $`X_n^G`$ is the image of the product of $`n`$ iid steps. The second equality is subadditivity. Length integrability and exponential growth imply $`H(\mu)<\infty`$.

**Theorem.**

```math
                    \{h_{F/N}: N\triangleleft F\}=[0,h_F].
```

Every value strictly below $`h_F`$ occurs on an elementary amenable quotient. More precisely, take the common quotient $`C`$ recording the pointer and all the signed port counts in [Section 1 of the setup](LOCAL.md#1-fixed-conventions). Every such value occurs on an extension of $`C`$ by a locally finite 2-group. The kernel of the map to the infinite dihedral pointer group is locally solvable. Only $`F`$ itself realizes $`h_F`$.

Here a locally finite 2-group means that every finitely generated subgroup is finite of order a power of two. Local solvability means that every finitely generated subgroup is solvable. In particular the spectrum restricted to proper quotients is $`[0,h_F)`$.

This answers in the affirmative the closedness question immediately after [Tamuz and Zheng, Theorem 1.1, p. 880](https://ems.press/content/serial-article-files/51221#page=2). The argument constructs a **single normal subgroup per value**. The target need not be computable. The assertion is an existence theorem.

## 2. Input to the construction

Every register system in [the setup](LOCAL.md) gives a solvable quotient with a map onto $`C`$. The entropy of $`C`$ is zero by [the nonlamp estimate](BOUNDARY.md#1-the-entropy-is-the-information-in-the-limiting-array). Its group is solvable since the port counts are abelian and the pointer acts by translation. In each register system the kernel over $`C`$ is a locally finite 2-group. Indeed the integer positions are functions of the counters and vanish in that kernel. A finite set of elements then generates inside finitely many anchors, with only finitely many lamp addresses at each. The remaining finite groups have order a power of two and act linearly at each address separately.

We use two assertions proved in the preceding files.

- There exist register systems with entropy arbitrarily close to $`h_F`$ by [recovering the free end](BOUNDARY.md#2-initial-systems-close-to-the-free-entropy).
- For any one of these systems or any subsequent register system $`A`$, any $`b<\infty`$ and any $`\epsilon>0`$, there is a finite chain of new systems starting at entropy zero, increasing in steps less than $`\epsilon`$, ending at entropy at least $`h_A-\epsilon`$. Each preserves **every** relation of $`A`$ whose pointer path has diameter at most $`b`$. This is [the interpolation step](OBSERVE.md).

Diameter here refers to the range of the letters of a word on the pointer line, starting at identity. Free reduction can only decrease that range. All occurrences of a word translated to a different starting site have the same diameter.

## 3. Preserving an upper bound at a finite time

Choose $`0< t< h_F`$. Begin with a register system $`A_1`$ with $`h_{A_1}>t`$. At stage $`j`$ choose $`n_j\ge1`$ such that

```math
                 H(X^{A_j}_{n_j})/n_j < h_{A_j}+2^{-j}.
```

For the original $`F`$-valued endpoint $`X^F_{n_j}`$ choose a finite set $`E_j\subset F`$ so large that the variable $`Z_j`$ obtained by reporting a single special symbol on $`E_j`$ and the endpoint itself off $`E_j`$ has entropy less than $`2^{-j}n_j`$. This is possible by summability of the entropy of that endpoint.

Choose $`b_j\ge j`$, nondecreasing, large enough to include the pointer diameters of **all** words $`u^{-1}v`$ for $`u,v\in E_j`$. Then any future quotient $`G`$ retaining the relations of $`A_j`$ on these words satisfies

```math
          H(X^G_{n_j})\le H(X^{A_j}_{n_j})+H(Z_j).\qquad\text{(1)}
```

Indeed the pair on the right determines the variable on the left. On the finite set, every two representatives of the same $`A_j`$-value have the same $`G`$-value. Outside it the full free word is given. There is no need for a factor map on the entire group.

Now take $`0<\epsilon_j<\min(2^{-j},(h_{A_j}-t)/2)`$. Apply the interpolation step with $`A_j,b_j,\epsilon_j`$. The last term has entropy strictly above $`t`$. Take the first term with entropy strictly above $`t`$ as $`A_{j+1}`$. This gives

```math
               t< h_{A_{j+1}}\le t+\epsilon_j.\qquad\text{(2)}
```

The relations just specified hold at all later stages by induction, since their pointer diameters do not change and $`b_j`$ is nondecreasing.

## 4. One limiting normal subgroup

Set

```math
             N=\{w\in F:w=1\ \text{in all sufficiently late }A_j\},
                 \qquad G=F/N .
```

This is a normal subgroup by the group operations on eventually trivial words. For every fixed word, its truth value as a relation eventually stabilizes. Once the diameter cutoff reaches the diameter of the word, triviality at any subsequent stage persists forever. A word never becoming trivial from that stage on is permanently nontrivial.

For fixed $`n`$,

```math
                    H(X^{A_j}_n)\longrightarrow H(X^G_n).
```

To check the assertion for an infinite step support, take any large finite set of free endpoints. Their partitions by equal images eventually agree in the two quotients. As in (1), the entropy difference in **either** direction is bounded by the entropy of the tail variable reporting only endpoints outside this set. This can be made arbitrarily small.

Consequently $`H(X^G_n)/n\ge t`$ for every $`n`$ by (2), so $`h_G\ge t`$. Conversely (1) holds for this $`G`$ at every $`n_j`$, hence

```math
                    h_G\le h_{A_j}+2^{1-j}\longrightarrow t .
```

This gives exact equality. The upper estimate is needed because entropy at a marked group limit can jump up.

## 5. The nature of the limiting group

All stages project to $`C`$, hence so does $`G`$. Take any finite list of words projecting to the identity pointer. Every concatenation of these words and their inverses has pointer range in one bounded interval, because each returns to identity. Choose one $`j`$ with $`b_j`$ larger than its diameter. Every relation in the subgroup they generate in $`A_j`$ is then a relation for the corresponding list in $`G`$, **simultaneously for all lengths**. Their subgroup in $`G`$ is therefore a quotient of their subgroup in the solvable group $`A_j`$. If the list projects to identity in $`C`$, the same argument gives a quotient of a finite 2-group by Section 2. This proves both local assertions. A directed union of finite groups is elementary amenable, and so is its extension by the solvable group $`C`$.

The lower endpoint is attained by $`C`$ itself and the upper by $`F`$. The free entropy is positive because the end boundary is nontrivial. For every proper quotient strict loss follows from the boundary argument in [Section 4 of the maximum proof](PROOF.md#4-recovering-prefixes-and-passing-to-entropy). No quotient exceeds the free value by data processing. $`\square`$

## 6. What the construction controls

All register systems, including the limit just constructed, have the same marking on $`C`$. The large finite group used to read one stage at the next can depend on the law, the target and the entire earlier construction. There is no assertion of a continuously varying marked group, a rate of convergence in the word metric, or a uniform derived length. The proof uses integrability of the spelled length for the recurrent pointer, for finite mean port traversals per return cycle, and for compression of the remote addresses. Finite entropy alone does not supply these estimates.
