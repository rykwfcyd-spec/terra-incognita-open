# How concentrated can a delayed convolution clock be?

[Overview](README.md) · [Construction](CONSTRUCTION.md) · [Interpolation of finite spectra](INTERPOLATION.md)

## 1. The gap is in the logarithm of the transform

Let $`\nu`$ be a finite **signed** real measure on $`[h,\infty)`$, $`h>0`$. Set

```math
 g(z)=\int (1-e^{-zs})\,\nu(ds),\qquad \mathrm{Re}z\ge0 .
```

The exponential $`\exp(-t g(z))`$ is the Laplace transform of a signed measure of total mass one, given by the convergent convolution series

```math
 \mu_t=e^{-t\nu([h,\infty))}\sum_{k\ge0}\frac{t^k}{k!}\nu^{*k}.
```

Use $`\delta_0`$ at index zero. The measures compose by adding times. A **delay** $`a>0`$ allows any signs before $`a`$ and requires $`\mu_t`$ to be a probability measure for every real $`t\ge a`$. A single positive member at $`t=a`$ already suffices for both lower bounds here. Neither the lengths nor their ratios have to lie on a lattice.

**Theorem 1.** Suppose one member is a probability with mean $`m>0`$ and standard deviation $`d`$. There is an absolute $`c>0`$ such that

```math
              d\ \ge\ c\min\{m,(m h^2)^{1/3}\}.                 \qquad\text{(1)}
```

In particular, with mean $`a`$ at the delay and $`h/a\to0`$, the smallest variance at that time is of order $`a^{2/3}h^{4/3}`$. The upper bound holds for a finitely supported signed measure on integer multiples of $`h`$, with mean $`t`$ at every allowed time and **strictly positive** probability at every nonnegative integer multiple of $`h`$.

**Theorem 2.** Fix $`a>0`$ and $`0<x<y`$. Over all such clocks with delay $`a`$, without constraints on their means or higher moments,

```math
       \inf\max\{|g(x)-x|,|g(y)-y|\}\asymp_{a,x,y} h^{4/3}
                            \qquad (h\downarrow0).             \qquad\text{(2)}
```

The lower bound is uniform when the two rates vary in a fixed compact subset of $`(0,\infty)`$ with separation bounded below, and the target $`z`$ can be replaced by $`\lambda z`$ for $`\lambda`$ in a fixed compact subset of $`(0,\infty)`$. The matching upper bounds are proved in [the construction](CONSTRUCTION.md).

For comparison, if $`\nu`$ is nonnegative and the mean is $`a`$ at time $`a`$, then the variance is $`a\int s^2\,\nu(ds)\ge ah`$. Equality is obtained with $`\nu=h^{-1}\delta_h`$. Allowing signs before the delay changes the **power** of the resolution in this variance. Merely requiring $`\mu_a`$ to have no mass in $`(0,h)`$ would not give (1). The gap in the signed exponent is essential.

## 2. A two-point inequality from complex contraction

If the member at time $`t_0>0`$ is a probability, the Laplace transform bound implies $`\mathrm{Re}g(z)\ge0`$ throughout the closed right half-plane. Suppose $`g`$ is not identically zero. Put $`c_0=\nu([h,\infty))`$. The mass at zero of $`\mu_{t_0}`$ is $`e^{-t_0 c_0}`$, hence $`c_0>0`$. We show that on the positive real axis,

```math
          \frac{g'(x)}{g(x)}\ \le\ \frac{h}{\sinh(hx)} ,
 \qquad
          \frac{g(y)}{g(x)}\ \le\;
                   \frac{\tanh(hy/2)}{\tanh(hx/2)}\quad(0\lt x\lt y).       \qquad\text{(3)}
```

The function $`w=(c_0-g)/(c_0+g)`$ has modulus at most one. Moreover $`R(z)=e^{hz} w(z)`$ is bounded there by $`\|\nu\|_{\rm TV}/c_0`$ because $`c_0-g`$ is the transform of a measure supported at or beyond $`h`$. On the boundary $`|R|\le1`$. The same holds inside by the bounded maximum principle, or by applying it to $`R(z)/(1+\epsilon z)`$ on large half-disks and then letting $`\epsilon\downarrow0`$.

At a positive real $`x`$, put $`b=hx`$, $`k=e^{-b}`$ and $`r=R(x)\in[-1,1]`$. The half-plane Schwarz–Pick inequality gives $`|R'(x)|\le(1-r^2)/(2x)`$. Logarithmic differentiation yields

```math
 \frac{x g'(x)}{g(x)}\le
           \frac{k(2br+1-r^2)}{1-k^2r^2}\le
           \frac{2kb}{1-k^2}.
```

For the second inequality the difference after clearing positive denominators and removing $`k`$ is

```math
 (1-r)\big[2b(1+k^2 r)-(1+r)(1-k^2)\big]\ge0 .
```

The bracket is affine in $`r`$, nonnegative at $`-1`$ and at $`1`$ by $`b\ge\tanh b`$. This proves the derivative estimate. Integrating gives the ratio. If $`g'(0)`$ exists and is finite, we also have

```math
                 g(x)\le \frac{2g'(0)}{h}\tanh(hx/2).          \qquad\text{(4)}
```

For fixed $`x,y`$ alone (3) gives an obstruction of order $`h^2`$. To obtain a stronger one we use actual concentration of the positive member.

## 3. From a short frequency interval to a positive real argument

We give the analytic estimate in detail. Suppose $`\phi`$ is bounded and holomorphic in the open right half-plane, continuous on the closed half-plane, real on the real axis, has nonnegative real part and $`\phi(0)=0`$. Write $`b=\phi'(0+)<\infty`$. Assume, for some $`R>0`$ and $`E>0`$,

```math
               |\phi(iu)-ibu|\le E u^2 \qquad (|u|\le R).
```

Then, with an absolute constant,

```math
                 0\le b-\phi(R)/R\le C E R.                  \qquad\text{(5)}
```

By scaling $`\phi(Rz)/R`$ it suffices to use $`R=1`$. Put $`V(u)=\mathrm{Re}\phi(iu)\ge0`$, even by reflection. The Poisson representation gives

```math
 \frac{\phi(z)}{z}=\frac{2}{\pi}\int_0^\infty
                       \frac{V(u)}{u^2+z^2}\,du,\qquad
 b=\frac{2}{\pi}\int_0^\infty \frac{V(u)}{u^2}\,du .          \qquad\text{(6)}
```

Indeed the first identity on positive reals is the ordinary Poisson formula for the bounded harmonic real part. Continue holomorphically into the half-plane. The second identity follows by monotone convergence. Here $`V(u)\le E u^2`$ up to one. We need

```math
                      \int_1^\infty V(u)u^{-4}\,du\le C E.    \qquad\text{(7)}
```

Choose once and for all a nonnegative smooth probability density $`w`$ supported inside $`(1/4,1/2)`$. In the real part of the first formula (6) with $`z=\epsilon+i s`$, subtract the second formula and integrate against $`w(s)ds`$. The left side in absolute value has limit at most $`E`$ as $`\epsilon\downarrow0`$, by the assumed estimate on the imaginary axis. For $`u\ge1`$ the limiting integral kernel, omitting $`2/\pi`$, is

```math
 \int w(s)\frac{s^2}{u^2(u^2-s^2)}\,ds\ \ge\ c u^{-4}.
```

Pass to the limit there by the bound $`C u^{-4}`$ on the subtracted kernel, for $`\epsilon`$ sufficiently small. For $`0<u\le1`$ the integral against $`V(u)`$ costs $`O(E)`$ uniformly in $`\epsilon`$. The subtracted $`1/u^2`$ is harmless. For the other term the average over $`s`$ of $`(u^2+(\epsilon+i s)^2)^{-1}`$ is bounded uniformly in $`u,\epsilon`$. For $`u\le1/8`$ this follows from the separation of the support of $`w`$. Otherwise use partial fractions with denominators $`\epsilon+i(s-u)`$ and $`\epsilon+i(s+u)`$ and prefactor $`1/(2iu)`$. In the first integral subtract $`w(u)`$ on $`|s-u|\le1`$ after extending $`w`$ by zero. Its difference is Lipschitz, and the integral of the constant part against $`(\epsilon+i(s-u))^{-1}`$ on that symmetric interval is bounded by $`\pi |w(u)|`$. These bounds prove (7) without needing a pointwise principal value estimate.

Finally subtract the formulas (6) at $`z=1`$ in the order $`b-\phi(1)`$. The kernel is $`1/(u^2(u^2+1))`$. Use $`V(u)\le Eu^2`$ up to one and (7) beyond. This proves (5). $`\square`$

## 4. Concentration of one member

Absorb its time parameter into the signed measure and write $`\mathbb E e^{-zX}=e^{-\phi(z)}`$ for the positive member. Assume the variance is finite and nonzero. Zero variance with positive mean is impossible since there is mass at zero. We have $`\phi'(0+)=m`$.

For $`|u|\le R=1/(2d)`$,

```math
 \big|\mathbb E e^{-iu(X-m)}-1\big|\le u^2d^2/2 .
```

Use the second-order remainder for the exponential and the zero mean of $`X-m`$. The logarithm near one is single valued along this interval. By continuity from the origin it agrees with $`-\phi(iu)+imu`$. Hence $`|\phi(iu)-imu|\le C u^2 d^2`$. Apply (5) and (4) to get

```math
        c m\min(1,h^2 R^2)
        \ \le\ m\left(1-\frac{\tanh(hR/2)}{hR/2}\right)
        \ \le\ m-\phi(R)/R
        \ \le\ C d .
```

For $`hR\ge1`$ this gives $`d\ge c' m`$. Otherwise $`d^3\ge c' m h^2`$. This proves (1).

## 5. A change of probability for two decay rates

Suppose at time $`a`$ both values in (2), with target $`\lambda z`$, have error at most $`\eta\to0`$. Let $`X\sim\mu_a`$, $`Y=e^{-xX}`$, $`y_0=e^{-x a\lambda}`$ and $`\beta=y/x>1`$. Then

```math
         \mathbb E Y=y_0+O(\eta),\qquad
         \mathbb E Y^\beta=y_0^\beta+O(\eta).
```

On $`[0,1]`$ the gap of the function $`w^\beta`$ above its tangent at $`y_0`$ is at least $`c(w-y_0)^2`$, by strict convexity and the positive second derivative at $`y_0`$. The constant can be uniform under the stated compactness conditions by continuity of the divided difference including at $`y_0`$. Hence $`\mathbb E(Y-y_0)^2=O(\eta)`$.

Tilt the law of $`X`$ by $`Y/\mathbb E Y`$. Under this probability

```math
                \mathbb E_{\rm tilt}(X-a\lambda)^2=O(\eta),
```

since $`(s-a\lambda)^2 e^{-xs}\le C(e^{-xs}-y_0)^2`$ for all $`s\ge0`$ (use the derivative at equality and boundedness at infinity). The tilted mean stays bounded away from zero. Its Laplace exponent is

```math
          a[g(z+x)-g(x)]
            =a\int(1-e^{-zs})e^{-xs}\,\nu(ds).
```

This is another signed exponent with the **same gap** $`h`$. Applying (1) to the tilted law proves $`\eta\ge c h^{4/3}`$. No estimate on the original higher moments or total variation of $`\nu`$ enters this argument. $`\square`$

## 6. Related methods

The representation by a signed exponent and the possible sets of real times giving probability laws belong to the theory of partly divisible and quasi-infinitely divisible laws. See [Zhang, Li and Kerns, Sections 1 and 4](https://arxiv.org/pdf/1701.03892). The use of a positive real part, the Poisson integral and constraints over frequency intervals is classical. [Ivanenko and coauthors](https://arxiv.org/pdf/1812.08319#page=8) discuss related integral representations and sum rules for Herglotz functions. Schwarz–Pick, the maximum principle and the exponential tilt are standard.

What we obtain here is a gap-dependent constraint on the concentration of a single probability within a signed convolution family. The analytic transfer (5) and removal of moment assumptions in Section 5 give the four-thirds lower bound for fitting two Laplace rates. [A matching construction](CONSTRUCTION.md) controls the time of positivity as the coefficients and degree vary.
