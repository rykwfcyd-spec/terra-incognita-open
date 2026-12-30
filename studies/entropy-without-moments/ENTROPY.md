# Convolution entropy, Rényi entropy and stationary actions

[Main estimate](PROOF.md) · [Varying groups](STABILITY.md)

All logarithms are natural. Start with **any** countable group and a step law $`\mu`$ of finite Shannon entropy. Write $`p_n=\mu^{*n}`$, $`h=\lim_n H(p_n)/n`$. For $`1<q\le2`$ let $`p=q/(q-1)`$ and

```math
  r_q(\mu)=\lim_n \|T_{p_n}\|_{q\to q}^{1/n},\qquad
  h_q=\lim_n \frac{-p\log\|p_n\|_q}{n}.
```

These limits are infima by submultiplicativity of operator norm and subadditivity of Rényi entropy (taking the product of two independent elements is a deterministic map). The first limit is also the spectral radius of convolution in the norm closure of the finitely supported convolutions on $`\ell^q`$. Testing on the point mass at the identity gives

```math
                  h\ge h_q\ge -p\log r_q(\mu).                       \qquad\text{(1)}
```

## 1. A bound from one part of a single convolution power

Fix $`n`$ and any $`0\le\sigma\le p_n`$ of positive mass $`m`$. Set $`A=\|T_\sigma\|_{2\to2}/m\in(0,1]`$. Interpolate $`\ell^1`$ and $`\ell^2`$ by Riesz–Thorin on the normalized part and bound the rest by its mass. Then

```math
               r_q(\mu)^n\le\|T_{p_n}\|_{q\to q}
                               \le 1-m+m A^{2/p}.
```

Consequently

```math
  \liminf_{q\downarrow1} -p\log r_q(\mu)
                  \ge \frac{2m}n\log\frac{m}{\|T_\sigma\|_{2\to2}}. \qquad\text{(2)}
```

The differentiation here is only of the explicit upper bound at fixed $`n`$.

Now suppose $`G`$ has a finite-index subgroup embedded in a finite direct product of word-hyperbolic groups. Apply (2) with $`\sigma=p_n\mathbf 1_{E_n}`$ from [the norm estimate](PROOF.md). The right side tends to $`h`$. Thus

```math
   \boxed{\displaystyle h=\lim_{q\downarrow1}h_q
       =\lim_{q\downarrow1} -\frac{q}{q-1}\log r_q(\mu)
       =\sup_{n,\sigma}\frac{2m}n\log\frac{m}{\|T_\sigma\|_{2\to2}}.} \qquad\text{(3)}
```

In the supremum it suffices to take finite restrictions of $`p_n`$. This proves equality of Avez entropy and convolution entropy without a length moment. Neither symmetry nor a generating hypothesis is needed.

For approach from **below**, on any group, if some $`H_\alpha(\mu)`$ is finite for $`0<\alpha<1`$, then $`\lim_{s\uparrow1}h_s=h`$. Indeed at fixed $`n`$, $`H_\alpha(p_n)`$ is finite and $`H_s(p_n)\to H(p_n)`$ by dominated convergence. Use the infimum over $`n`$ and $`h_s\ge h`$. If all these one-step entropies are infinite, each convolution power has infinite $`H_s`$ as well by retaining just one possible initial product of $`n-1`$ steps. There is no two-sided assertion for arbitrary finite Shannon entropy.

For instance in a free group on $`a,b`$, give $`a^{2^k}b`$, $`k\ge2`$, probabilities proportional to $`1/(k(\log k)^3)`$. The step entropy is finite and the logarithmic length moment infinite. The positive word uniquely records the successive letters of this alphabet, so $`h=H(\mu)>0`$. All orders strictly between zero and one give infinite entropy. One may also mix this law with positive mass on the four usual generators and inverses to have semigroup generation while retaining the infinite left side and infinite log moment. Formula (3) still applies.

## 2. Rigidity for a stationary action

Let $`(X,\nu)`$ be a $`\mu`$-stationary probability space with a nonsingular $`G`$-action. Nonsingularity is automatic for a law whose support generates $`G`$ as a semigroup. Put $`K_g=d g_*\nu/d\nu`$,

```math
             \Xi(g)=\int\sqrt{K_g}\,d\nu,\qquad
             h_\mu(X)=\sum_g\mu(g)D(g_*\nu\Vert\nu).
```

Assume that its unitary Koopman representation $`\pi`$ on $`L^2(X,\nu)`$ is weakly contained in the regular representation. In particular $`\|\pi(\sigma)\|\le\|T_\sigma\|_{2\to2}`$ on finite sums, and $`\Xi(g)=\langle\pi(g)1,1\rangle\in(0,1]`$.

The cocycle chain rule and stationarity give

```math
      n h_\mu(X)=\sum_g p_n(g) D(g_*\nu\Vert\nu)\le H(p_n).
```

For the upper bound, $`K_g\le 1/p_n(g)`$ for steps of positive $`p_n`$-mass by stationarity. For additivity, expand $`\log K_{uv}(uvx)=\log K_u(uvx)+\log K_v(vx)`$ and average over $`x\sim\nu`$ and independent products $`u,v`$ of the respective lengths. The averaged absolute integrals are finite since the negative part of $`t\log t`$ is bounded and the positive part is controlled by the entropy bound.

By Jensen under $`g_*\nu`$, $`D(g_*\nu\Vert\nu)\ge-2\log\Xi(g)`$. Apply Jensen again on any finite part $`\sigma`$ as in (2), using $`\Xi\le1`$ on the remainder. We get

```math
 n h_\mu(X)\ \ge\ -2\sum_g p_n(g)\log\Xi(g)
 \ \ge\ 2m\log\frac m{\sum_g\sigma(g)\Xi(g)}
 \ \ge\ 2m\log\frac m{\|T_\sigma\|_{2\to2}} .
```

On the groups of (3) use the good sets once more. Hence

```math
         h_\mu(X)=h=\lim_n-\frac2n\sum_g p_n(g)\log\Xi(g).
```

This does not assert that the unweighted ordinary sum of the coefficients has the same exponent. It is the **averaged logarithm** that occurs here.

## 3. Scope relative to prior work

- [Anderson-Sackaney, de Laat, Samei and Wiersma, Theorems 1.1 and 6.2](https://arxiv.org/pdf/2410.19689#page=3) give the stationary conclusion with a log moment and [convolution equality](https://arxiv.org/pdf/2410.19689#page=26) with a positive power moment under rapid decay. Their [later Theorem 3.11](https://arxiv.org/pdf/2610.12268#page=14) covers locally compact groups including an RD case with a positive power moment and a separate Kunze–Stein case. The interpolation principle and inequality (1) belong to this circle of results. Our input is the finite restriction at almost full mass, for the specified discrete groups.
- [Golubeva, Pan and Tamuz, p. 5](https://arxiv.org/pdf/2307.15827#page=5) discuss continuity at one on hyperbolic groups. [Yao, Theorem 1.1](https://arxiv.org/pdf/2604.15803#page=2) proves right continuity for pair rapid decay with a moment condition, including the case of the trivial subgroup. Thus the finitely supported group case here already has a prior solution. We remove length conditions on the stated class. We do not settle the general homogeneous-space problem or give a formula for each fixed order from equality of the limits in (3).
