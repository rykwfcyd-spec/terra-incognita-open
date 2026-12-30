# Exact escape speeds in every fixed degree

[Local records](WINDOWS.md) · [Prior work](README.md)

## 1. Statement

Fix $`d\ge3`$. On infinite simple $`d`$-regular Cayley graphs with any prescribed finite lower bound on girth, the exact range of the speed of simple random walk is

```math
                              [0,(d-2)/d].
```

Only the tree attains the right endpoint. Every smaller value is attained with $`d`$ involutory generators in a group which is both residually finite at two and an extension of the infinite dihedral group by a locally finite 2-group. In particular these groups are elementary amenable. A locally finite 2-group means that every finitely generated subgroup is finite of order a power of two.

Here the speed is $`v=\lim_n\mathbb E|X_n|/n=\inf_{n\ge1}\mathbb E|X_n|/n`$ for the word metric of the given generating set. Subadditivity gives the formula, and the subadditive ergodic theorem gives the same almost sure speed. The construction uses no added generators as the target varies.

## 2. The upper endpoint

For any inverse-paired generating set of size $`d`$, keeping only the inverse relations gives a regular tree cover. It is the Cayley graph of the free product of one copy of $`\mathbb Z`$ per distinct inverse pair and one copy of $`C_2`$ per involution. A simple random walk projects to the given walk, hence its speed is at most the tree speed $`(d-2)/d`$ by the [radial calculation](START.md#2-reading-one-edge-is-enough).

If there is a cycle, fix a nonempty reduced relation $`w`$ of length $`\ell`$. Conditional on the radius $`m`$ in the tree, the reduced word is uniform among the reduced words of length $`m`$. Divide it into disjoint blocks of length $`\ell+1`$, ignoring a terminal remainder. Given all preceding letters, there is a probability bounded below by a positive constant depending only on $`d,\ell`$ that the last $`\ell`$ letters of a block equal $`w`$. Indeed there is a choice of the first letter avoiding the two possible forbidden adjacencies. Delete those occurrences in the quotient. This saves at least $`\ell`$ times their count in length. Taking expectations and using the positive linear speed of the tree proves strict loss.

## 3. A small change in threshold suffices

We work with the [switch systems](WINDOWS.md) on $`\Lambda=*_{i=1}^d C_2`$. Fix an old system $`A`$ with width bound $`B`$, and a target $`0<t<v(A)`$. Given any tolerance $`\epsilon>0`$ and diameter cutoff $`b`$, there exists a system $`A'`$ of the same general form with

```math
                            t\lt v(A')\lt t+\epsilon.                    \qquad\text{(1)}
```

It preserves every old relation whose spelled pointer diameter is at most $`b`$. Its switches on any interval of diameter at most $`b`$ generate a finite 2-group.

Indeed for each $`W>4B`$, finite replacement $`Q`$ and $`R>10W`$, [the lower bound](LOWER.md) and [the upper bound](UPPER.md) give

```math
 \begin{split}
 \limsup_n |v(A_{Q,W,R})-M_R(Q,n)|&\le E(W,R),
 \\ v(A)&\le \liminf_n M_R(A,n)+E(W,R),
 \\ E(W,R)&=C_d\big(B^2/W+\sqrt{B/W}+\sqrt{W/R}+(3/4)^{W/2}\big).
 \end{split}
```

Enlarge $`C_d`$ to cover both estimates. Choose $`\delta>0`$ with $`4\delta<\min(t,v(A)-t,\epsilon)`$. Take $`W`$ sufficiently large, then an integer $`R_0>\max(10W,b)`$ sufficiently large, that $`E(W,R)<\delta`$ and the [cost of changing $`R`$ by one](VISITS.md#2-moving-the-threshold) is less than $`\delta`$ for every $`R\ge R_0`$. Now choose a single $`Q`$ by [finite approximation](VISITS.md#3-finite-and-infinite-records) so that the limsup of the discrepancy between $`M_{R_0}(Q,n)`$ and $`M_{R_0}(A,n)`$ is below $`\delta`$.

The speed at $`R_0`$ then exceeds $`v(A)-3\delta>t`$. The speed for sufficiently large $`R`$ is below $`t`$, since $`Q`$ is fixed and the cost tends to zero in the [specified order of limits](VISITS.md#3-finite-and-infinite-records). Two successive speeds differ by less than $`3\delta`$. Take the value immediately before the first speed at most $`t`$. No monotonicity assumption is needed. This proves (1), and [the separation of the intervals](WINDOWS.md#3-one-new-system) gives the two algebraic properties.

## 4. Taking the limit at exactly the prescribed value

Given $`0<t<(d-2)/d`$, start with a local system $`A_1`$ of speed greater than $`t`$ by [the three-site argument](START.md). To impose the desired girth, take a finite 2-group image $`F_0`$ of $`\Lambda`$ separating all nonempty reduced words up to the prescribed length by [residual finiteness at two](WINDOWS.md#2-local-records).

At stage $`j\ge1`$ take the diagonal marked image $`G_j`$ in $`A_j`$ and $`F_0,\ldots,F_{j-1}`$. It has speed $`v(A_j)`$ by [the finite-kernel estimate](FINITE.md). Choose $`n_j\ge1`$ with

```math
                \mathbb E|X_{n_j}^{G_j}|/n_j < v(A_j)+2^{-j}.
```

Take nondecreasing cutoffs $`b_j\ge\max(j,2n_j)`$. Choose $`F_j`$ by [the finite observation lemma](FINITE.md) for $`A_j,b_j,j`$. Choose $`A_{j+1}`$ by Section 3 with $`b=b_j`$ and $`\epsilon=2^{-j}`$.

Every $`G_j`$ relation of pointer diameter at most $`b_j`$ remains a relation in $`G_{j+1}`$, by the two choices and the retention of the earlier finite images. It therefore persists forever. In particular every fixed word stabilizes as a relation or a nonrelation. Take the quotient $`G`$ by the normal subgroup of eventually trivial words. At any fixed time $`n`$ the finite-time distances converge to those in $`G`$. One only has to compare words of length $`n`$ to representatives of length at most $`n`$, a finite list of equality tests. Thus $`\mathbb E|X_n^G|/n\ge t`$ for every $`n`$. In the other direction every shortest representation used at time $`n_j`$ in $`G_j`$ remains valid in $`G`$, since the comparison words have length at most $`2n_j`$. Hence

```math
                     v(G)\le v(A_j)+2^{-j}\ \longrightarrow t.
```

This gives exact equality, including the upper bound at the marked group limit.

The group $`G`$ projects to $`D`$ and to every $`F_i`$. If a word is nonidentity in $`G`$ and trivial in every $`F_i`$, it must eventually be nonidentity in the $`A_j`$ coordinate. Once $`j`$ exceeds its length this is detected in $`F_j`$, a contradiction. In particular $`G`$ is residually finite at two and the prescribed girth is retained. Every finite list of elements of the kernel over $`D`$ has representatives starting and ending with the pointer at 0, all in some interval of diameter at most $`b_j`$. Any product of these representatives and inverses stays in that interval. In $`A_{j+1}`$ they generate a finite 2-group, so they do also in $`G_{j+1}`$ by the finite observations. Every relation among them there persists in $`G`$, by the diameter bound irrespective of length. Their subgroup in $`G`$ is therefore a quotient of that finite 2-group.

For $`t=0`$ use the diagonal image in $`D`$ and $`F_0`$ alone. Its speed is zero by the diffusive line projection and the finite kernel, and $`D`$ is residually finite at two by taking the line modulo arbitrarily large powers of two. The tree itself gives the remaining endpoint. $`\square`$
