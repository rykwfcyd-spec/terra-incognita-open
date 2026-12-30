# How much holding is needed to fit several decay rates exactly?

[Overview](README.md) · [Lower bound](PROOF.md) · [Uniform coefficient lemma](CONSTRUCTION.md#4-a-uniform-coefficient-lemma)

## 1. The method and its threshold

Suppose a finite stochastic matrix $`A_h`$ acts on specified modes with eigenvalues $`e^{-h\lambda_i}`$ for fixed distinct rates $`\lambda_1,\ldots,\lambda_k>0`$. For $`0\le p<1`$ with $`p\le\min_j(A_h)_{jj}`$ set

```math
 R_h=(A_h-pI)/(1-p),\qquad z_i=(e^{-h\lambda_i}-p)/(1-p).
```

We ask for a real polynomial $`f`$ satisfying

```math
  f(1)=0,\qquad f(z_i)=-h\lambda_i,\qquad
  [z^n]\exp(x f(z))\ge0\quad(n\ge0,\ x\ge a/h).                 \qquad\text{(1)}
```

Here $`a>0`$ is fixed. This produces a single matrix $`H=f(R_h)/h`$ with the prescribed action on all modes. Its exponential is stochastic at every real $`t\ge a`$. Reversibility in given masses is preserved if $`A_h`$ is reversible. Strict positivity of all coefficients gives strict positivity of the matrix exponential if $`A_h`$ is irreducible, since off-diagonal communication is preserved.

**Theorem.** For $`k\ge2`$ the smallest amount of holding that must be available for (1) has order $`h^{1/3}`$ as $`h\downarrow0`$, with constants depending only on $`a`$ and the rates.

- Necessity holds for any feasible $`p`$, even with an absolutely summable power series instead of the polynomial, and nonnegative coefficients required only at $`x=a/h`$.
- If at least $`C h^{1/3}`$ holding is available, one can choose a $`p`$ within that allowance and achieve (1) with strictly positive coefficients.

This concerns the specified common power series in $`R_h`$. Other matrix exponential constructions need not satisfy the lower bound. For a single positive rate, even $`p=0`$ works by taking $`f(z)=h\lambda_1(z-1)/(1-e^{-h\lambda_1})`$.

## 2. Necessity

It suffices to take $`p\le1/2`$. For small $`h`$ all $`z_i>0`$. Set $`x_i=-h^{-1}\log z_i`$. Then $`x_i=\lambda_i/(1-p)+O(p h)`$ uniformly. Indeed the second derivative in $`s`$ of $`-\log((e^{-s}-p)/(1-p))`$ is $`O(p)`$ for small nonnegative $`s`$.

The exponent $`g(s)=-f(e^{-hs})/h`$ has the signed measure $`h^{-1}\sum_{j\ge1} f_j\delta_{jh}`$ and defines a probability at $`a`$. At each $`x_i`$ its value is $`\lambda_i`$, hence differs from $`(1-p)x_i`$ by at most $`Cph`$. The arguments stay in a compact positive interval and any two stay separated. [Theorem 2](PROOF.md#1-the-gap-is-in-the-logarithm-of-the-transform) gives $`Cph\ge c h^{4/3}`$, as claimed.

## 3. A small change to the polynomial

Use $`F_m`$ in [the construction](CONSTRUCTION.md#2-a-construction-with-three-ranges-of-degrees) for $`m`$ a large power of two, and put

```math
 \mu=M_{F_m}(1),\qquad p=V_{F_m}(1)/\mu,\qquad
 f^{(0)}(z)=(1-p)F_m(z)/\mu .
```

Then $`p\asymp 1/m`$. The first two derivatives in $`v`$ of $`f^{(0)}(e^v)`$ at zero match those of $`\log(p+(1-p)e^v)`$, namely $`1-p`$ and $`p(1-p)`$. The analytic function

```math
 L_m(u)=m^3\{\log(p+(1-p)e^{u/m})-f^{(0)}(e^{u/m})\}
```

using the logarithm at one satisfies $`|L_m(u)|\le C|u|^3`$ on $`|u|\le1`$. The third derivative in $`v=u/m`$ of the logarithm is uniformly bounded there. That of $`f^{(0)}(e^v)`$ is bounded by $`e^6 W_{f^{(0)}}(1)=O(1)`$.

Fix a large integer $`\ell`$ and then a much larger integer $`N>(k+2)\ell+6`$. Add a positive block

```math
       T_m(z)=\frac{e^{-N/(2\ell)}}{m^4}
                    \sum_{j=Nm}^{(N+1)m}(z^j-1).
```

Use $`w=z^{\ell m}-1`$ as coordinate. Interpolate the analytic function

```math
       L_m\!\left(\frac{\log(1+w)}{\ell}\right)
             -m^3 T_m\!\left((1+w)^{1/(\ell m)}\right)
```

at zero with multiplicity three and at $`w_i=z_i^{\ell m}-1`$ with multiplicity one each. The resulting real polynomial $`A_m(w)`$ has degree at most $`k+2`$ and zero constant. For fixed $`\ell,N`$ the nodes lie within $`|w|\le1/16`$ if $`mh`$ is sufficiently small. On $`|w|=1/8`$ the modulus of the function is at most $`C(\ell^{-3}+e^{-N/(4\ell)})`$ by $`|\log(1+w)|\le1/7`$. Thus every coefficient of $`A_m`$ is bounded by $`C_k\ell^{-3}`$ when $`N`$ is sufficiently large in terms of $`\ell`$. To see uniformity at the coalescing nodes, bound each divided difference at $`d+1`$ nodes by the contour integral of the function divided by the corresponding $`d+1`$ linear factors, with prefactor $`1/(2\pi i)`$. Each factor has modulus at least $`1/16`$ on this circle. Expanding the Newton basis changes the bound only by a constant depending on $`k`$.

Define

```math
       D_m(z)=m^{-3} A_m(z^{\ell m}-1),\qquad
       f(z)=f^{(0)}(z)+D_m(z)+T_m(z).
```

The interpolation at the $`z_i`$ gives $`f(z_i)=\log(p+(1-p)z_i)=-h\lambda_i`$ exactly. That at zero in $`w`$ keeps $`f(1)=0`$ and the first two derivatives in $`\log z`$ unchanged. It remains to check coefficient positivity for the entire time range.

## 4. Why the correction does not spoil the sign

The nonconstant terms of $`D_m`$ have degrees $`j\ell m`$, $`1\le j\le k+2`$, and coefficients bounded by $`C_k/(m\ell)^3`$. For $`0<r\le e^{1/(\ell m)}`$,

```math
       |\Delta_{D_m}(r,\theta)|\le C_k \frac r{\ell m}(1-\cos\theta)
```

by $`1-\cos(j\ell m\theta)\le(j\ell m)^2(1-\cos\theta)`$. For $`\ell`$ large enough this costs at most half the angular bound for $`f^{(0)}`$ by (4) and (5) of [the construction](CONSTRUCTION.md#3-controlling-the-entire-circle).

For $`r\ge e^{1/(\ell m)}`$,

```math
 \begin{aligned}
 |\Delta_{D_m}(r,\theta)|
    &\le C_k\ell^{-1} m^{-3}r^{(k+2)\ell m}\min\{1,(m\theta)^2\},
 \\ \Delta_{T_m}(r,\theta)
    &\ge c e^{-N/(2\ell)} m^{-3}r^{Nm}\min\{1,(m\theta)^2\}.
 \end{aligned}
```

The constant $`c`$ is absolute. Indeed, for any $`m+1`$ consecutive integers the sum of $`1-\cos(j\theta)`$ is at least $`m+1-|\sum_{j=0}^m e^{ij\theta}|`$. For $`m|\theta|\le1`$, subtract the squared modulus of the latter sum from $`(m+1)^2`$ and use the quadratic bound on all pair differences, then divide by at most $`2(m+1)`$. For larger $`m|\theta|`$ use the geometric sum for $`m|\theta|\ge 2\pi`$ and uniform convergence of the normalized sum to $`\int_0^1 e^{ibv}dv`$ at $`1\le |b|=m|\theta|\le2\pi`$, whose modulus stays below one. Thus increasing $`N`$ makes the second bound dominate twice the first throughout this range. In both ranges

```math
 \tfrac12(\Delta_{f^{(0)}}+\Delta_{T_m})
      \ \le\ \Delta_f\ \le\;
                 \tfrac32(\Delta_{f^{(0)}}+\Delta_{T_m}).       \qquad\text{(2)}
```

It follows by division by $`\theta^2`$ and passage to zero that $`V_f\asymp V_{F_m}+V_{T_m}`$. For $`r\le1`$ the new block adds at most $`C_N r/m`$ to $`V`$, and both changes together add at most $`C_{k,\ell,N}r`$ to the absolute third moment bound. For $`r\ge1`$ the new block contributes between $`c_{\ell,N} r^{Nm}/m`$ and $`C_N r^{(N+1)m}/m`$ to $`V`$. All absolute third moments together are bounded by $`C_{k,\ell,N} r^{(N+1)m}`$. On $`|\theta|\le 1/((N+1)m)`$ the positive block has its quadratic lower bound termwise. Outside that interval use its displayed angular estimate (valid for all $`r\ge1`$) and the $`r\theta^2/m`$ term from $`F_m`$ via (2). These are precisely the uniform coefficient lemma's hypotheses with $`P=N,Q=N+1,\delta=1/(N+1)`$. Coefficients of fixed positive degrees are uniformly bounded and the linear coefficient is bounded below.

Hence all coefficients are strictly positive for $`x\ge C_*m^3`$, with constants independent of $`h,m`$ once $`mh`$ is small. Take the largest dyadic $`m`$ for which $`C_*m^3\le a/h`$. Then $`mh\to0`$, $`p\asymp h^{1/3}`$, and (1) holds. This completes the proof. $`\square`$

The method uses the ability to discard any *smaller* common holding probability. It gives no assertion for a preassigned larger value of $`p`$ with all its excess already removed. In particular, a lower bound on the **average** holding probability would need a different argument.
