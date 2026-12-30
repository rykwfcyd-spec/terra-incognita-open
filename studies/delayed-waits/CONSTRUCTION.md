# A signed polynomial that becomes a clock on the required scale

[Lower bounds and statements](PROOF.md) · [Interpolation](INTERPOLATION.md)

## 1. What must be uniform

For a real polynomial $`f(z)=\sum f_j z^j`$ with $`f(1)=0`$ define

```math
 M_f(r)=\sum j f_j r^j,\quad V_f(r)=\sum j^2 f_j r^j,\quad
 W_f(r)=\sum j^3 |f_j|r^j,\quad
 \Delta_f(r,\theta)=f(r)-\mathrm{Re} f(re^{i\theta}).
```

The first two quantities at one are mean and variance per unit time for the probabilities with generating function $`\exp(xf(z))`$, if its coefficients are nonnegative. We will produce polynomials with mean one and variance of order $`1/m`$, where $`m`$ ranges over large powers of two. The key estimate is that for **all** real $`x\ge C m^3`$ and **all** integers $`n\ge0`$ the coefficient of $`z^n`$ in $`\exp(xf(z))`$ is strictly positive. The constant must not grow with $`m`$ or the coefficient index.

## 2. A construction with three ranges of degrees

Fix large positive constants $`A,\alpha,B`$ in that order as below. They are unrelated to the time variables. Write $`\mathcal D_m=\{2,4,8,\ldots,m\}`$. Use

```math
 \begin{aligned}
 F_m(z)={}&2(z-1)-\tfrac12(z^2-1)+\frac{\alpha}{m}(z-1)
 \\ &+\frac{A}{m}\sum_{j\in\mathcal D_m}
                  \left[(z-1)-\frac{z^j-1}{j^2}\right]
 \\ &+\frac{B}{m^4}\sum_{j=5m}^{6m}(z^j-1).                     \qquad\text{(1)}
 \end{aligned}
```

The first two terms alone have mean one and variance zero. They give a poor angular bound on circles of radii just above one. Each bracket in the middle sum has **zero variance contribution** and improves the angular bound on the unit circle beyond its own angular scale. The last block handles the long tail of the coefficients. In particular

```math
 M_{F_m}(1)=1+O((\log m)/m),\qquad
 V_{F_m}(1)\asymp m^{-1},\qquad W_{F_m}(1)=O(1).               \qquad\text{(2)}
```

These follow directly from $`\sum_{\mathcal D_m} j\le2m`$ and the length and degrees of the last block.

## 3. Controlling the entire circle

Use $`|\theta|\le\pi`$ and interpret ratios at zero by their limits. Write $`b=m|\theta|`$,

```math
 D_j(\theta)=\frac{1-\cos(j\theta)}{j^2(1-\cos\theta)}
       \ \le\ \min(1,\pi^2/(j\theta)^2).
```

The first upper bound follows by factoring $`1-e^{ij\theta}`$. A useful estimate for each fixed integer $`H\ge2`$ is

```math
       \sum_{j=Hm}^{(H+1)m}(1-\cos(j\theta))
                  \ge c_H m\min(1,b^2).                       \qquad\text{(3)}
```

For $`b`$ small use the quadratic bound termwise. For $`b`$ larger than a fixed absolute constant use the geometric sum bound $`\pi/|\theta|`$ for the absolute value of the complex exponential sum. In a fixed compact range of $`b`$ strictly between zero and infinity, Riemann sums divided by $`m`$ converge uniformly to the continuous strictly positive integral of $`1-\cos(bv)`$ on $`[H,H+1]`$. This proves (3) for all large $`m`$.

For $`0<r\le1`$, divide $`\Delta_{F_m}`$ by $`r(1-\cos\theta)`$. The first two terms give $`2-r(1+\cos\theta)`$, and each bracket gives $`1-r^{j-1}D_j(\theta)\ge0`$. Therefore

```math
       \Delta_{F_m}\ge c r(1-r+m^{-1})\theta^2 .
                                                                    \qquad\text{(4)}
```

In this range $`V_{F_m}(r)\asymp r(1-r+m^{-1})`$. For the upper bound use $`\sum_{\mathcal D_m}(1-r^{j-1})\le2m(1-r)`$, and the lower bound follows from (4). Also $`W_{F_m}(r)\le C r`$.

For $`r\ge1`$ put $`t=m\log r`$. We claim

```math
 \Delta_{F_m}(r,\theta)
    \ge c\,\frac{r}{m}(1-\cos\theta)
          +c\,m^{-3}r^{5m}\min(1,b^2).                        \qquad\text{(5)}
```

Here and below constants independent of $`m`$ can change from line to line. First,

```math
 \begin{aligned}
 \sum_{\mathcal D_m}(1-D_j)&\ge c_1\log(1+b)-C_1,
 \\ \sum_{\mathcal D_m}(r^{j-1}-1)D_j
           &\le C_2 t e^t/(1+b).
 \end{aligned}                                                \qquad\text{(6)}
```

For the first bound count the scales $`j|\theta|\ge2\pi`$, each contributing at least $`3/4`$. For the second use $`r^{j-1}-1\le t e^t j/m`$ and split the dyadic geometric sums at $`j|\theta|=1`$. Their total with weights $`(j/m)\min(1,\pi^2/(j\theta)^2)`$ is $`O(1/(1+b))`$.

Normalize by multiplying $`\Delta_{F_m}`$ by $`m/[r(1-\cos\theta)]`$. The first two terms contribute at least $`-2m(r-1)\ge-2t e^{t/m}`$. The next two contributions together are bounded below by

```math
 \alpha + A\{c_1\log(1+b)-C_1-C_2t e^t/(1+b)\}.
```

By (3) **half** the last block contributes at least $`c_2 B e^{(5-1/m)t}/(1+b^2)`$.

If $`b\ge e^{3t/2}`$, then $`e^{t/m}\le(\pi m)^{2/(3m)}\le3`$, $`te^t/(1+b)`$ is bounded and $`\log(1+b)\ge3t/2`$. First choose $`A`$ and then $`\alpha`$ so that the sum before the last block is at least one. If $`b<e^{3t/2}`$ the half block contributes at least $`c_3 B e^{3t/2}`$ for $`m\ge2`$. This dominates the possible negative $`O_A(1+t e^t)`$ uniformly by choosing $`B`$ large enough. Restoring the unused half block proves (5).

For later use put $`H_m(r)=B m^{-4}\sum_{j=5m}^{6m}j^2 r^j`$. For $`r\ge1`$,

```math
 \begin{aligned}
 c\,r^{5m}/m\le H_m(r)\le C r^{6m}/m,\quad
 V_{F_m}(r)&\asymp H_m(r)+r/m,
 \\ W_{F_m}(r)&\le C r^{6m},
 \\ \Delta_{F_m}(r,\theta)&\ge c V_{F_m}(r)\theta^2
                       \qquad (|\theta|\le 1/(6m)).          \qquad\text{(7)}
 \end{aligned}
```

For the upper bound on $`V`$, all terms other than the last block contribute together at most $`\alpha r/m`$, by taking the limit in the normalized formula at angle zero. The unused half block gives the required lower bound on $`V`$ and the last line of (7), as each $`|j\theta|\le1`$ there. For $`W`$ use (2).

## 4. A uniform coefficient lemma

The estimates for $`0<r\le1`$ following (4) and in (4), together with (5)–(7), suffice. We specify a slightly more general criterion to use also for interpolation. Assume the following for a family $`f=f_m`$ of polynomials with uniformly bounded coefficients of each fixed positive degree and $`f_1`$ bounded below by a positive constant. Constants below are common to the family.

- For $`0<r\le1`$, $`V_f(r)\asymp r(1-r+1/m)`$, $`W_f(r)\le C r`$, $`\Delta_f\ge c V_f(r)\theta^2`$.
- For $`r\ge1`$, $`c r^{P m}/m\le V_f(r)\le C r^{Q m}/m`$, $`W_f(r)\le C r^{Qm}`$, where $`1<P<Q<3P/2`$ are fixed. For some fixed $`\delta>0`$ we have $`\Delta_f\ge c V_f(r)\theta^2`$ for $`|\theta|\le\delta/m`$. Elsewhere on the circle require

```math
   \Delta_f\ge c\left(r\theta^2/m+r^{Pm}/m^3\right).
```

**Lemma.** For all sufficiently large $`m`$, every coefficient of $`\exp(x f)`$ is strictly positive for all real $`x\ge C_0 m^3`$ with a common $`C_0`$.

For $`n>0`$ choose the unique $`r`$ solving $`x M_f(r)=n`$. Indeed $`r M_f'(r)=V_f(r)>0`$, the limit at zero is zero and that at infinity is infinite. Put $`s=(x V_f(r))^{-1/2}`$. By the circle coefficient formula the sign is that of the real integral

```math
       \int_{-\pi}^{\pi}
       \exp\{x(f(re^{i\theta})-f(r))-in\theta\}\,d\theta .
```

For $`\theta=s y`$ the exponent differs from $`-y^2/2`$ by at most $`\rho |y|^3/6`$ with

```math
              \rho=\frac{W_f(r)}{\sqrt x\, V_f(r)^{3/2}}.
```

If $`r\le1/2`$, then $`M_f(r)\asymp r`$ by integration of $`V_f/r`$, so $`\rho+s=O(n^{-1/2})`$. If $`1/2\le r\le1`$ then $`\rho=O(m^{3/2}/\sqrt x)`$ and $`s=O(\sqrt{m/x})`$. If $`r\ge1`$ the same two bounds follow by $`Q<3P/2`$.

Choose a large fixed $`T`$ so that a Gaussian tail $`\int_{|y|\ge T}e^{-c y^2}dy`$ using the angular bounds is small compared with one. Next take $`C_0`$ and a lower cutoff for $`n`$ sufficiently large. Then $`|\theta|\le Ts`$ is inside the quadratic range, and its contribution divided by $`s`$ is arbitrarily close to $`\int_{-T}^T e^{-y^2/2}dy`$ by the remainder estimate. The rest of the quadratic range costs at most the indicated Gaussian tail times $`s`$.

For $`r\ge1`$ the part outside that range has absolute integral at most

```math
 C\sqrt{m/(x r)}\exp(-c(x/m^3) r^{Pm}).
```

Dividing by $`s`$ costs at most $`C r^{Qm/2}`$ in the prefactor. The exponential makes the ratio uniformly small for large $`C_0`$, since $`r^{Pm}\ge1`$. This proves positivity at all indices above the fixed cutoff. For each remaining fixed index remove $`e^{xf_0}`$ from the coefficient. What is left is a polynomial in $`x`$ with bounded coefficients and leading coefficient $`f_1^n/n!`$ bounded away from zero, including $`1`$ when $`n=0`$. This proves the lemma. $`\square`$

## 5. Consequences for physical waiting times

Take $`f=F_m/M_{F_m}(1)`$ in the lemma. Its hypotheses hold by (4)–(7) with $`P=5,Q=6`$ and $`\delta=1/6`$, since the rescaling tends to one. For given $`h,a>0`$ and large $`a/h`$, choose the largest power of two $`m`$ with $`C_0 m^3\le a/h`$. Thus $`m\asymp (a/h)^{1/3}`$. Set

```math
       g(z)=-h^{-1} f(e^{-hz}),\qquad
       \nu=h^{-1}\sum_{j=1}^{6m} f_j\delta_{jh}.
```

This gives the exponent in [the main theorem](PROOF.md#1-the-gap-is-in-the-logarithm-of-the-transform). At every $`t\ge a`$ the coefficients at $`x=t/h`$ are positive and sum to one since $`f(1)=0`$. In units of $`h`$ they are exactly the waiting time probabilities. The mean is $`t`$ and the variance is $`th V_f(1)\asymp th/m`$. In particular at $`t=a`$ this gives the matching order $`a^{2/3} h^{4/3}`$.

At fixed positive $`z`$ Taylor's formula and $`W_f(1)=O(1)`$ give

```math
              g(z)=z-\tfrac12 h V_f(1)z^2+O_z(h^2).
```

This proves the matching order in [Theorem 2](PROOF.md#1-the-gap-is-in-the-logarithm-of-the-transform) for fixed $`a`$. Multiplying $`g`$ by a fixed positive $`\lambda`$ and using the construction at delay $`a\lambda`$ gives the corresponding other linear targets. The estimates are uniform for these parameters in compact positive sets.

The saddle method is classical, compare [Lévy's paper on exponentials of polynomials](https://www.numdam.org/item/ASENS_1937_3_54__231_0/) and [De Angelis on large powers](https://vdeangel.xula.edu/Publications/asy.pdf). What is needed here is a uniform onset for polynomials of increasing degree and vanishing variance. The dyadic corrections control the angles between the local saddle and the scale of the final block. A proof at each fixed polynomial with no onset estimate would not give the required rate.
