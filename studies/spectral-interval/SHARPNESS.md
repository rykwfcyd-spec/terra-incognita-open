# What equality in the edge Cheeger bound forces

[Energy convention](CHAIN.md) · [Stationary and Poisson observations](DIRECTIONS.md)

## 1. A correction involving subset sums

Take a symmetric finite generating probability $`\mu`$ on a countable group, $`P f(x)=\sum_s\mu(s) f(xs)`$ and $`\rho=\|P\|_2`$. Write $`c=c_1`$ for the normalized edge Cheeger constant and $`c_l`$ for the bottom of the $`l`$-energy with the [factor one half](CHAIN.md#1-statement). Assume $`0< c<1`$ and put

```math
     r=\sqrt{1-c^2},\qquad p=(1-c)/2,\qquad
     q=(1+c)/(1-c),\qquad b=\sqrt q.
```

Thus $`r=pb+(1-p)/b`$. Let $`\Sigma`$ be the finite set of all subset sums of the step masses, including zero. We claim the strengthened estimate

```math
           \rho\ \le\ r-
          \frac{(b-b^{-1})^2}{4(b+r)}\,\mathrm{dist}(p,\Sigma)^2 .\qquad\text{(1)}
```

In particular for a degree-$`d`$ simple walk the only possible positive $`c`$ at sharpness are $`(d-2k)/d`$ with integers $`1\le k< d/2`$. Away from zero and these values there is a uniform gap at fixed degree. This also restricts **approximate** equality, with an explicit correction.

Use a nonnegative finitely supported $`f`$ with $`\|f\|_2=1`$. Integrate over directed edges with weights $`\mu(s)`$ and counting measure at $`x`$. Let $`M,m`$ be the larger and smaller of $`f(x),f(xs)`$ and $`t=\frac12\sum(M^2-m^2)`$. Coarea on $`f^2`$ gives $`t\ge c`$, while $`\sum M^2=1+t`$ and $`\sum m^2=1-t`$. Thus

```math
 \sum (M-bm)^2
     =1+t+b^2(1-t)-2b\langle f,Pf\rangle
     \le 2b(r-\langle f,Pf\rangle).\qquad\text{(2)}
```

This proves $`\rho\le r`$ by maximizing the Rayleigh quotient. Symmetry and nonnegative entries suffice for this norm characterization.

Give each step at $`x`$ sign $`\sigma(x,s)=1`$ if $`f(xs)>f(x)`$ and $`-1`$ otherwise. Write $`p_x`$ for the total weight of its positive signs. The squared error of replacing $`f(xs)`$ by $`b^{\sigma(x,s)} f(x)`$ is at most $`(M-bm)^2`$. Averaging in $`s`$, then using $`\|(P-r)f\|_2^2\le 2r(r-\langle f,Pf\rangle)`$ and the elementary two-term square bound, gives

```math
        (b-b^{-1})^2 \sum_x f(x)^2(p_x-p)^2
                       \le4(b+r)(r-\langle f,Pf\rangle).
```

Every $`p_x`$ lies in $`\Sigma`$, proving (1).

## 2. Equality at any one exponent greater than one

For $`1\le l<\infty`$ set

```math
     J_l(t)=\left(((1+t)/2)^{1/l}-((1-t)/2)^{1/l}\right)^l
                           \quad(0\le t\le1).
```

Then $`c_l\ge J_l(c)`$ and equality for one $`l>1`$ is equivalent to $`\rho=r`$. In this event equality holds for **all** $`l`$, with $`c_l=(q^{1/l}-1)^l/(q+1)`$.

Indeed for a finitely supported probability $`a`$ on vertices, sample directed edges with mass $`\mu(s)(a_x+a_{xs})/2`$ and observe

```math
                     T=\frac{|a_x-a_{xs}|}{a_x+a_{xs}} .
```

This is a probability and null edges can be ignored. Its mean is at least $`c`$ by coarea. The energy of $`a^{1/l}`$ equals $`\mathbb E J_l(T)`$. The function $`J_l`$ is increasing and strictly convex for $`l>1`$. For example set $`u=((1-t)/(1+t))^{1/l}`$. Its derivative on the interior is $`(1-u)^{l-1}(1+u^{1-l})/2`$, strictly increasing as $`u`$ decreases. Jensen proves the bound. Near equality at any fixed $`l>1`$ forces $`T\to c`$ in probability by strict convexity and compactness. The **same** probabilities then approach equality at every exponent by continuity. Use $`c_2=1-\rho`$ and $`J_2(c)=1-r`$.

## 3. The heights and all the walk norms

At $`\rho=r`$ there is a function $`H:G\to\mathbb Z`$ with $`H(1)=0`$ such that at every $`x`$

```math
 H(xs)-H(x)\in\{-1,1\}\quad(s\in\mathrm{supp}\,\mu),\qquad
          \sum_{s:H(xs)>H(x)}\mu(s)=p .\qquad\text{(3)}
```

Here and below $`1`$ denotes the group identity. In particular the graph must be bipartite. To see this take $`f_n`$ as in Section 1 with $`\langle f_n,Pf_n\rangle\to r`$. Translate the sign patterns to a root $`X`$ of law $`f_n^2`$, using $`\sigma(Xy,s)`$ at $`y`$. On the compact space of sign arrays take a subsequential weak limit. For a fixed word $`w=s_1\cdots s_k`$ with successive vertices $`y_0=1,\ldots,y_k`$, one has

```math
  \sum_x\left|f_n(xw)-f_n(x)b^{\sum_{i=1}^k\sigma(xy_{i-1},s_i)}\right|^2
                                      \longrightarrow0.\qquad\text{(4)}
```

Telescope the one-step errors from (2) over the fixed word, using translation and multipliers bounded by $`b`$. On every closed word from identity the sign sum therefore vanishes in the limit. Countably many such words suffice for a well-defined integral from the root, including reversal along every edge. The positive weight at each fixed vertex $`y`$ tends in probability to $`p`$. Indeed Section 1 gives the vanishing error weighted by $`f_n(xy)^2`$, and (4) transfers it to weights $`f_n(x)^2`$ since the multiplier is bounded below by $`b^{-|y|}`$ for a fixed spelling. The limit is supported on (3).

For $`1< l<\infty`$ and $`l'=l/(l-1)`$ we now have the exact norm

```math
                   \|P\|_{\ell^l\to\ell^l}
               =a_l=\frac{q^{1/l}+q^{1/l'}}{q+1}.\qquad\text{(5)}
```

The functions $`w=q^{H/l}`$ and $`w^{l-1}`$ are positive eigenfunctions with the same eigenvalue $`a_l`$. For nonnegative $`g`$, Hölder gives $`(Pg)^l\le(Pw)^{l-1}P(g^l/w^{l-1})`$. Summing proves the upper bound by symmetry. For the reverse bound, test in duality with $`a^{1/l},a^{1/l'}`$ for the minimizing probabilities of Section 2. Symmetrizing the edges expresses the pairing as the mean of

```math
       ((1+T)/2)^{1/l}((1-T)/2)^{1/l'}
            +((1-T)/2)^{1/l}((1+T)/2)^{1/l'}.
```

As $`T`$ concentrates at $`c`$ this tends to $`a_l`$. At $`l=1,\infty`$ the norm is one.

## 4. Context

The edge Cheeger inequality and its history appear in [Kassabov and Pak, Section 6.1](https://ems.press/content/serial-article-files/54862#page=19). For a general weighted graph theory of $`p`$-energies see [Keller and Mugnolo, Section 3](https://arxiv.org/pdf/1509.06062#page=6). Coarea, Hölder, the positive-function bound and compactness are standard. The point here is the simultaneous sharpness, the explicit subset-sum penalty, and the [common limit for directions](DIRECTIONS.md) that permits comparison with the entropy equality problem.
