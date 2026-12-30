# Rare prescribed words and entropy below order one

[The question of Golubeva, Pan and Tamuz, p. 4](https://www.tamuz.caltech.edu/papers/renyi.pdf#page=4)

## 1. The result

Let a finitely generated group $`G`$ act transitively on a countably infinite set $`X`$, on the **left**. Fix $`o\in X`$. Write $`W=A^{(X)}\rtimes G`$ for the restricted permutational wreath product with a nontrivial finitely generated group $`A`$. The group $`G`$ moves a lamp at $`x`$ to one at $`gx`$. We use right multiplication of successive increments in $`W`$.

**Theorem.** Suppose some symmetric probability $`\theta`$ on $`G`$ of finite first word moment gives a transient walk $`x\mapsto gx`$ at $`o`$. For every finitely supported probability $`\mu`$ generating $`W`$ as a semigroup,

```math
                    h_a(\mu)>0\qquad(0<a<1).
```

No symmetry of $`\mu`$ or assumption on how it changes lamps is needed. The same conclusion holds if the group of the walk merely maps onto $`W`$ with the indicated hypotheses, since distinguishing fewer endpoints can only decrease Rényi entropy.

Here and below $`h_a(\mu)`$ is the limiting Rényi entropy per step of the endpoint, with natural logarithms. At $`a=1`$ use Shannon entropy, also denoted by $`h`$. The limits used here exist by subadditivity.

In particular the conclusion holds for the [exponential-growth example of Bartholdi and Erschler, Theorem A and Example 4.11](https://arxiv.org/pdf/1107.5499#page=13), with **every** nondegenerate finitely supported law. They take two copies of the first Grigorchuk group acting on a product of two orbits, with a nontrivial finite lamp. The resulting group is torsion. For a torsion group, generation as a group already gives generation as a semigroup. Every finite-support law there has $`h=0`$ by their theorem and the entropy criterion. Consequently on this example the set of positive orders with positive rate is **exactly** $`(0,1)`$.

More generally their [Theorem B](https://arxiv.org/pdf/1107.5499#page=3) hypotheses suffice. Their [Proposition 4.5, Lemma 4.6 and proof of Theorem 4.1](https://arxiv.org/pdf/1107.5499#page=11) supply $`\theta`$ itself on $`G`$, before the addition of lamps. Inverting the action convention has no effect for the symmetric law. Section 5 below also gives a short construction in that case.

## 2. Converting a rare step into ordinary letters

We first give a comparison on any finitely generated group with a finite semigroup-generating law $`\mu`$. A *block* is a finite word in supported increments. Let $`Q`$ be a distribution on blocks with positive finite mean length $`m`$ and endpoint law $`\nu`$. Write $`N`$ for the length, which may be zero, and let

```math
            C=\mathbb E\,D\big(Q(\cdot\mid N)\Vert\mu^{\otimes N}\big)
```

be the conditional relative entropy. Then

```math
                   h_a(\mu)\ \ge\ \frac{h(\nu)-aC/(1-a)}m.             \qquad\text{(1)}
```

Finite mean length ensures finite entropy, by comparison with a geometric length and uniform letters.

Concatenate $`k`$ independent blocks, keeping the total length $`T`$ and product $`Y`$. Compare with a second experiment with the **same law of the lengths**, and ordinary independent letters given those lengths. Under the second experiment the product law given $`T`$ is $`\mu^{*T}`$. The chain rule and data processing give

```math
                   \mathbb E\,D(Q_{Y\mid T}\Vert\mu^{*T})\le k C .
```

For probability vectors $`q,p`$ the elementary inequality

```math
          H(q)-\frac{a}{1-a}D(q\Vert p)\le H_a(p)
```

follows by comparing $`q`$ to the normalization of $`p^a`$. Apply it given $`T`$ and use $`H(Y)\le H(T)+H(Y\mid T)`$. We get

```math
       H(\nu^{*k})\le H(T)+\mathbb E H_a(\mu^{*T})+\frac{a}{1-a}kC.
```

The first term is $`O(\log(km+1))`$ by the geometric bound. For any $`\eta>0`$, $`H_a(\mu^{*j})\le j(h_a(\mu)+\eta)+C_\eta`$ for all $`j`$. Divide by $`k`$ and take limits to prove (1). In particular there is no charge for recovering the individual block boundaries from the observed endpoint.

Take the ordinary block law to be an independent bounded random length followed by ordinary letters. Occasionally, with probability $`t`$, replace the whole block by a prescribed random word of finite mean length $`M`$. The cost in (1) is bounded by

```math
                       C\le t M\log(1/\min_{s\in{\rm supp}\mu}\mu(s)).
                                                                         \qquad\text{(2)}
```

Indeed retain the choice of block type in both experiments before using data processing. We will use this for a $`\theta`$-step lifted from $`G`$ to $`W`$ without lamp changes. It has a spelling of finite mean length. Choose a shortest expression in fixed symmetric generators of $`G`$, and for each such generator fix a word over the support of $`\mu`$ giving the pure move.

## 3. An escape probability divided by the frequency of replacement

Consider an irreducible doubly stochastic transition matrix $`P`$ on $`X`$, possibly nonreversible. Let $`R`$ be a symmetric stochastic matrix with $`\sum_{j\ge0} R^j(o,o)<\infty`$. Write $`P_t=(1-t)P+tR`$ and $`e_t`$ for the probability starting at $`o`$ of no return to $`o`$ at positive times under $`P_t`$. Then

```math
                             \lim_{t\downarrow0}e_t/t=\infty.         \qquad\text{(3)}
```

For a finite set $`F`$ containing $`o`$, let $`f`$ be the probability of hitting $`o`$ before exiting $`F`$, counting a hit at time zero. Set $`f=0`$ off $`F`$. Since $`f(o)=1`$ and $`f`$ is harmonic in $`F\setminus\{o\}`$,

```math
 \begin{aligned}
   \Pr_o^{P_t}(\text{exit }F\text{ before returning})
        &=\langle f,(I-P_t)f\rangle\\
        &=(1-t)\mathcal E_P(f)+t\mathcal E_R(f),
 \qquad
 \mathcal E_S(f)=\tfrac12\sum_{x,y}S(x,y)(f(y)-f(x))^2 .
 \end{aligned}
```

Exit occurs almost surely by irreducibility and finiteness. The left side decreases to $`e_t`$ along an exhaustion. The energy identity uses counting measure and double stochasticity.

If (3) fails, choose $`t_i\downarrow0`$ and sufficiently large finite sets giving finitely supported functions $`0\le f_i\le1`$ with $`f_i(o)=1`$, $`\mathcal E_P(f_i)\to0`$ and $`\mathcal E_R(f_i)`$ bounded. Every fixed $`P`$-path from $`o`$ shows $`f_i(x)\to1`$ at its endpoint, hence pointwise everywhere.

For each fixed $`l\ge0`$, symmetry and Cauchy–Schwarz give

```math
 |\langle R^l\delta_o,f_i\rangle|^2\le
        \mathcal E_R(f_i)\sum_{j\ge2l}R^j(o,o).
```

To see this, first use the positive operator $`I-rR`$ at $`0<r<1`$ in the two factors of Cauchy–Schwarz, with its inverse on $`R^l\delta_o`$. Expand the inverse as a geometric series and take $`r\uparrow1`$. The left side tends to one as $`i\to\infty`$ for each $`l`$. The right side is uniformly small for large $`l`$ by transience, a contradiction. This proves (3).

## 4. Extracting entropy even from correlated switches

Choose the ordinary block length uniformly from $`0,\ldots,L`$, with $`L`$ large enough to have a supported word for a prescribed nonidentity switch at $`o`$, with no base move. Take $`L\ge1`$. The ordinary block law has a component of mass $`b>0`$ in which a fair coin chooses the empty word or that word. Split off equal positive masses of the two. **Both** outcomes have identity projection to $`G`$.

Mix in the prescribed $`\theta`$-words with probability $`t`$ as in (2), independently per block, and denote the block product law by $`\nu_t`$. Let $`g_i`$ be its successive projections to $`G`$. A coin at block $`i`$ contributes at the site

```math
                      x_i=g_1\cdots g_{i-1}o .
```

Condition on the types of all blocks, all words except the fair coin choices and all base moves. At each distinct site that has a coin, keep one of those coins unrevealed and reveal the others. The remaining coins give distinct endpoint configurations. Indeed two possible values at one site are distinguished by cancellation of fixed factors on the left and right, even in a noncommutative lamp group. The choices do not affect other sites.

Count just the indices with a coin and $`x_i`$ different from **all** earlier $`x_j`$. Being new depends only on the earlier base increments, independently of the current block. For $`1\le j<i`$, equality $`x_i=x_j`$ is equivalent to $`g_j\cdots g_{i-1}o=o`$. Reading backwards from $`i-1`$, these products act on $`o`$ by successive left moves. Hence the chance of a new site at $`i`$ is the chance of no return in the first $`i-1`$ steps of $`P_t`$, with $`P`$ induced by the ordinary block and $`R`$ by $`\theta`$. The matrix $`P`$ is doubly stochastic as a mixture of permutations and irreducible by generation. Thus

```math
                 h(\nu_t)\ge (1-t)b(\log 2)e_t .
```

This use of new sites is the inverted-orbit method of [Bartholdi and Erschler, Lemmas 3.1–3.2](https://arxiv.org/pdf/1107.5499#page=5). The projections seen in chronological order need not form a Markov chain on $`X`$.

By (3) this lower bound dominates any fixed multiple of $`t`$ as $`t\downarrow0`$. Equations (1)–(2) now prove the theorem for each $`0<a<1`$. $`\square`$

## 5. When a power bound gives the required transient walk

Suppose a symmetric walk $`\sigma`$ on $`G`$ has $`\mathbb E|Z_n|\le Cn^\gamma`$ in word length and its action returns to $`o`$ with probability at most $`C n^{-\delta}`$, where $`0\le\gamma<\min(1,\delta)`$. Choose $`\gamma<\beta<\min(1,\delta)`$ and sample the time $`N`$ with probabilities proportional to $`n^{-1-\beta}`$ on the positive integers. The law of $`Z_N`$ has finite first moment. For $`k`$ independent times, the sum is at least their maximum $`M_k`$. One has

```math
          \Pr(M_k\le x)\le \exp(-c k x^{-\beta})\quad(x\ge1),
          \qquad \mathbb E M_k^{-\delta}\le C' k^{-\delta/\beta}.
```

The expectation follows by integrating the distribution function against $`\delta x^{-1-\delta}`$. Thus the action return probabilities after subordination are summable. This is the time change used for Theorem B cited above, with the maximum giving the needed bound directly.

## 6. Limits

The [ordinary lamplighter result of Golubeva, Pan and Tamuz, Theorem 2](https://www.tamuz.caltech.edu/papers/renyi.pdf#page=4) covers finite lamps over $`\mathbb Z`$ with symmetric finitely supported generating walks. Our transient-action hypothesis is a different condition. For example symmetric finite-first-moment laws on $`\mathbb Z`$ cannot be transient on the usual line. Indeed for their characteristic function $`\phi`$, $`1-\phi(s)\le C |s|`$ by the moment bound. Fourier inversion for the resolvent gives a divergent integral at zero as its parameter tends to one.

The theorem excludes the examples above as answers to the question on p. 4. It is not a classification of exponential growth groups. The proof uses independent information at distinct sites, and a symmetric transient law on the action with summable spelling cost. Neither is supplied just by the definition of exponential growth.
