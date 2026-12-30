# Recovering the free boundary in solvable quotients

[Spectral instability](../tree-quotient/APPROXIMATION.md)

## 1. The assertion

Write $`F=F_d`$ for the free group of rank $`2\le d<\infty`$. Suppose the support of $`\mu`$ generates $`F`$ as a semigroup and the expected word length of a step is finite. There is no symmetry assumption. Write $`h(G,\mu)`$ for the asymptotic Shannon entropy in nats per step on a marked quotient, always pushing the **same** measure to the quotient.

**Theorem.** There are proper solvable quotients $`G_R`$ of $`F`$, each virtually metabelian, with

```math
         h(G_R,\mu)< h(F,\mu),\qquad
         \lim_{R\to\infty} h(G_R,\mu)=h(F,\mu).\qquad\text{(1)}
```

One sequence works for every such $`\mu`$. In particular the entropies of the free solvable groups $`F/F^{(k)}`$ increase to the free entropy as the derived length tends to infinity. Here increase permits equality between successive terms.

[Tamuz and Zheng, Theorem 1.1, p. 880](https://ems.press/content/serial-article-files/51221#page=2) show that the entropy spectrum over quotients has no isolated points with the possible exception of its maximum. Formula (1) removes that exception. This argument alone gives no reason for the spectrum to be closed.

The main assertion behind (1) is stronger than convergence of a number. In the coupling by the original sequence of increments, **every fixed finite prefix of the limiting infinite reduced word** can be decoded with error tending to zero from a shift-invariant observation of the walk on $`G_R`$. The observation consists of parities on finitely many edges.

## 2. A common transient projection

Let $`K`$ be the kernel of reduction of the abelianization modulo two. Then

```math
               Q=F/[K,K]
```

is an extension of the finite group $`(\mathbb Z/2)^d`$ by the normal lattice $`K/[K,K]\simeq\mathbb Z^r`$ of rank $`r=1+2^d(d-1)>2`$. This rank follows by lifting the bouquet of $`d`$ loops to its $`2^d`$-sheeted connected cover and counting edges outside a spanning tree. We will use the following bound with positions $`S_j`$ of the walk projected to $`Q`$,

```math
            b_N=\sup_{z\in Q}\sum_{j\ge N}\Pr(S_j=z)\to0 .\qquad\text{(2)}
```

Here is a proof that also works for a general finite extension of a lattice of rank greater than two. First make the walk lazy by mixing its law equally with a hold. Some fixed convolution power of the lazy step dominates a positive multiple of the law uniform on zero and the positive and negative basis vectors of the lattice. Indeed the support generates as a semigroup and the hold pads all the words to the same length. In a sequence of independent blocks of this length, realize the dominated law by independent Bernoulli choices with this fixed positive probability. Except for exponentially small probability, a positive fraction of all blocks are chosen. Condition on the choices and all unchosen blocks. Moving the selected factors to the left conjugates them by known elements, since the lattice is abelian and normal. There are only finitely many resulting lattice automorphisms. A positive fraction of the selected factors therefore undergo the same automorphism.

A sum of $`m`$ independent such lattice steps has maximum atom $`O_r((m+1)^{-r/2})`$. By Fourier inversion integrate the absolute $`m`$-th power of $`(1+2\sum_{k=1}^r\cos t_k)/(1+2r)`$ on the torus. The absolute value is strictly below one off zero and at most $`e^{-c|t|^2}`$ near zero. The common automorphism preserves the bound, and the remaining independent steps and incomplete block cannot increase it. Thus the lazy positions have summable maximum atoms. To remove the holds, each original time $`j`$ occurs on average twice, entirely at lazy times $`\ge j`$. Equivalently $`\sum_{l\ge j}2^{-l}{l\choose j}=2`$. Summing for $`j\ge N`$ gives (2).

## 3. Keeping a large ball and a small amount of path information

Use finite nilpotent quotients $`D_R`$ of $`F`$ injective on the word ball of radius $`R`$. For a direct construction, take polynomials in $`d`$ noncommuting variables over a prime field of characteristic $`>2R`$, deleting terms of degree above $`2R`$. Map generator $`s_i`$ to $`1+X_i`$ in the group of units of constant term one. The filtration by degree of the augmentation ideal makes this group nilpotent, since commutators add filtration degrees. In a nonempty reduced word of length at most $`2R`$, collect consecutive equal generators into nonzero signed powers. The monomial formed by taking one variable from each run has coefficient the product of the exponents, nonzero in the field. Indeed it has no equal consecutive variables, so each run must contribute exactly one. This separates the ball. Use the image as $`D_R`$.

Let $`B_R`$ be the diagonal image of $`F`$ in $`Q\times D_R`$, with its marked Cayley graph. It projects to $`Q`$ and is locally the original tree on arbitrarily large balls as $`R`$ grows. It is virtually abelian and solvable. Let $`E_R`$ denote the unoriented edges in this graph. A word in the free generators determines its endpoint in $`B_R`$ and the parity of the number of traversals of **each** edge. Canceling an adjacent inverse pair leaves these data unchanged. Concatenation translates the second edge record by the first endpoint and adds modulo two. We have therefore defined a homomorphism with image

```math
       G_R\ \le\ \left(\bigoplus_{E_R}\mathbb Z/2\right)\rtimes B_R .
```

The marking sends a generator to its endpoint and a toggle of the edge traversed. The groups are solvable and virtually metabelian. They are proper quotients since $`F`$ is not solvable. All the choices so far are independent of $`\mu`$.

At a step given by an arbitrary word, traverse its reduced spelling to update the parities. Every fixed edge has an almost surely eventual parity. In fact (2) controls late traversals **uniformly over $`R`$**. For one specified oriented edge and the $`k`$-th letter of an increment $`g`$, arriving at the required starting vertex of that edge prescribes a single possible projected position in $`Q`$ before the increment. This position depends on the edge and $`g,k`$. The increment is independent of the preceding walk. Thus the expected number of such traversals during increments following time $`N`$, summed over letters and both orientations of an unoriented edge, is at most

```math
                           2 b_N\sum_g\mu(g)|g| .\qquad\text{(3)}
```

The same bound applies on the original tree with the same projection to $`Q`$. At $`N=0`$ it proves stabilization. Taking the limit of a lamp at a named edge of the absolute graph is invariant under deleting any finite initial segment of the **positions in $`G_R`$**. The current position already includes the accumulated parities. Consequently these limiting lamps are measurable on the Poisson boundary. No identification of the full boundary of a wreath product is required.

## 4. Recovering prefixes and passing to entropy

Couple all walks by the same increments in $`F`$. Fix a positive depth $`l`$. On the tree, parity at any time is exactly the indicator that the edge lies in the reduced word at that time. The limiting parities through depth $`l`$ give the first $`l`$ letters of the limiting end. Convergence and identification of the end as the Poisson boundary hold by [Kaimanovich, Theorems 7.6–7.7](https://arxiv.org/pdf/math/9802132#page=23). Equivalently one can see stabilization of all the prefixes directly from (3) and transience.

Match the finite list of edges through depth $`l`$ with the corresponding edges in $`B_R`$ for $`R>l+1`$. Given any error tolerance, choose $`N`$ so that by (3) a later traversal of one of these edges in either walk is unlikely. For this fixed $`N`$, the probability that the total word length of the first $`N`$ steps exceeds $`R-1`$ tends to zero. Otherwise the parities in question agree through time $`N`$ by injectivity. Thus the limiting lamp vector recovers the prefix in the asserted probability sense. On invalid patterns take any default prefix.

Let $`U`$ be the original first increment and $`\mathcal B_R`$ the invariant information of the quotient walk. The Poisson boundary entropy formula gives

```math
 h(G_R,\mu)= I(U;\mathcal B_R).
```

Indeed the first projected increment is a function of $`U`$, and given it the later projected walk uses independent increments, so knowing the rest of $`U`$ adds nothing. For the projected increment the identity is the usual formula, obtained by integrating the relative entropies of the conditional boundary laws against their common marginal. See [Tamuz and Zheng, Sections 1–2](https://arxiv.org/pdf/1903.01312#page=3) for the boundary convention and [Kaimanovich's entropy criterion](https://arxiv.org/abs/math/9802132). All one-step entropies are finite since the length has finite mean and the number of words of each length grows at most exponentially.

By data processing, for each fixed $`l`$ the liminf of these mutual informations is at least the information between $`U`$ and the true length-$`l`$ prefix. Indeed the decoded prefix differs with probability tending to zero, so the conditional entropy of the true prefix given the decoded one tends to zero on that fixed finite alphabet. Letting $`l\to\infty`$ gives $`h(F,\mu)`$ by the end identification and continuity of mutual information on increasing sigma fields. The opposite bound holds for every quotient by projecting each endpoint.

For strictness, the quotient boundary is a factor of the free boundary by projecting paths. Equality in entropy would make this factor an isomorphism, by [Tamuz and Zheng, Proposition 2.1 and Lemma 2.2](https://arxiv.org/pdf/1903.01312#page=5). A nonidentity kernel element acts trivially on the factor whereas on the free boundary it fixes only two ends. The hitting law has no atoms. Otherwise the finite set of maximal atoms is preserved by the support by stationarity and hence by the entire group, which has no finite orbit on ends. This proves (1). Finally, for each $`R`$ the quotient $`G_R`$ factors through $`F/F^{(k)}`$ for all sufficiently large $`k`$. Monotonicity gives the assertion on free solvable groups. $`\square`$

## 5. Comparison

Recording edge flows on a quotient is classical, for example in Magnus embeddings. [Silva, Section 1](https://arxiv.org/pdf/2603.14599#page=1) describes this connection and studies continuity in the step distribution on a fixed free solvable group. [Frisch and Silva](https://arxiv.org/abs/2310.10160) study the identification of boundaries from stabilized lamp configurations. Here the marked quotients vary. The point is to preserve a fixed transient projection through every approximation while increasing the injectivity radius and retaining only edge parities. This gives uniform control of the order of the time and quotient limits.
