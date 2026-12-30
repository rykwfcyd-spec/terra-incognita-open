# How much room must there be beyond twice the mean?

[Overview](README.md) · [Majority intervals](WINDOW.md) · [Construction with a degree budget](BLOCKS.md)

## 1. The tradeoff

Consider probability polynomials $`P`$ with no zeros in the open unit disk, and write

```math
       n=P'(1)>0,\qquad N=\deg P,\qquad D=N-2n,\qquad
       d^2=\mathrm{Var}(X).
```

The simple root bound gives $`D\ge0`$. For $`n\ge1`$ we will show

```math
           d^3\ge c\,\max\left\{n,\frac{n^2}{D+\sqrt n}\right\}.       \qquad\text{(1)}
```

Conversely, for an integer degree **budget** $`N\ge2n`$ and a prescribed real mean $`n\ge1`$, there is such a polynomial of degree at most $`N`$ with

```math
           d^3\le C\,\max\left\{n,\frac{n^2}{N-2n+\sqrt n}\right\}.   \qquad\text{(2)}
```

The constants are absolute. The distinction between degree and budget avoids any need for padding a polynomial with vanishingly small highest coefficients. The [upper bound](BLOCKS.md) takes most work. At the endpoint $`N=2n`$, (1) already has the square-root scale of the binomial standard deviation. In fact there the exact minimum variance is $`n/2`$.

Thus allowing a degree only $`o(n)`$ above twice the mean cannot give $`d=O(n^{1/3})`$. Any fixed positive fractional surplus suffices. For example, a surplus of order $`n^{3/4}`$ gives optimal standard deviation of order $`n^{5/12}`$.

## 2. An upper bound on the exponent from the degree

Write $`\phi(t)=-\log P(e^{-t})`$. Each root $`\zeta`$ contributes to $`\phi'(t)`$ the real part of $`r/(r-\zeta)`$, $`r=e^{-t}`$. Since $`|\zeta|\ge1`$, this is at most $`r/(1+r)`$ for $`0<r\le1`$. Indeed with $`u=r/\zeta`$, the real part of $`-u/(1-u)`$ is largest at $`u=-r`$ on $`|u|\le r<1`$. At $`r=1`$ take limits, since $`1`$ is not a root. Consequently

```math
 n\le N/2,\qquad \phi(t)\le N\log\frac{2}{1+e^{-t}}
              \le N(t/2-c_0t^2)\qquad(0\le t\le1),             \qquad\text{(3)}
```

where $`c_0>0`$ is absolute. If $`n=N/2`$, every root is on the unit circle, since a root of larger modulus contributes strictly less than $`1/2`$ at one. Then each root $`e^{i\theta}`$ contributes $`1/(4\sin^2(\theta/2))`$ to the variance by another derivative. The lower bound $`N/4`$ is attained at $`P(z)=((1+z)/2)^N`$.

## 3. A lower bound a little farther along the real axis

We claim, for all $`t>0`$,

```math
                 n-\phi(t)/t \le C(d+d^3t^2).                 \qquad\text{(4)}
```

First assume there are no zeros even on the closed disk, so that the logarithm has absolutely summable Taylor coefficients and the signed exponent proof applies. Use $`R=1/(2d)`$ in [Sections 3 and 4](PROOF.md#3-from-a-short-frequency-interval-to-a-positive-real-argument). The variance is positive since $`P(0)>0`$ and $`n>0`$. In the variable scaled by $`R`$, write $`V(u)=\mathrm{Re}\phi(iRu)`$. The centered characteristic function bound gives $`V(u)\le C u^2`$ on $`[0,1]`$ and (7) there gives $`\int_1^\infty V(u)u^{-4}du\le C`$. Subtracting the two Poisson formulas for $`\phi(Rz)`$ at $`z=t/R`$ gives

```math
 n-\phi(t)/t=\frac{2}{\pi R}\int_0^\infty
            V(u)\frac{(t/R)^2}{u^2(u^2+(t/R)^2)}\,du .
```

Use $`u^{-2}`$ for the kernel up to one and $`(t/R)^2u^{-4}`$ beyond. This proves (4). For boundary roots use the tilted polynomial $`P(rz)/P(r)`$ and let $`r\uparrow1`$. All moments and the real exponent converge.

Combine (3) and (4) to find

```math
                  c_0 N t\le D/2+C d+C d^3 t^2 \quad(0\lt t\le1).
```

We already have $`d^3\ge c n`$ by [the majority bound](WINDOW.md#1-a-statement-just-about-polynomials). Choose $`t=c_1 n/d^3`$ with $`c_1>0`$ small enough for $`t\le1`$ and for absorption of the quadratic term into the left side. This gives $`n^2\le C(D+d)d^3`$. If $`d\ge\sqrt n`$ the assertion is immediate. Otherwise replace $`d`$ in the parentheses by $`\sqrt n`$. This proves (1). $`\square`$

## 4. A majority instead of a mean

In fact, fix $`\alpha\in(1/2,1)`$, allow any degree at most $`N`$ and specify a real **center** $`n\ge1`$, without fixing the mean. The least half-width $`d`$ to cover probability at least $`\alpha`$ satisfies

```math
  d\asymp_\alpha \max\left\{
        n^{1/3},\left(\frac{n^2}{(N-2n)_+ +\sqrt n}\right)^{1/3},
        (2n-N)_+\right\}, \qquad x_+=\max(x,0).                    \qquad\text{(5)}
```

For $`N\ge2n`$ the upper bound follows from (2) and Chebyshev. For $`N<2n`$ use the fair binomial of degree $`N`$ and add $`n-N/2`$ to the half-width about its own mean.

For the lower bound, [the window argument](WINDOW.md#transfer-without-a-moment) gives, with $`R=\gamma/d`$, both $`|\phi(R)/R-n|\le C_\alpha d`$ and
$`\int_1^\infty \mathrm{Re}\phi(i R u) u^{-4}du\le C_\alpha`$.
For $`t\le R`$, $`\phi(t)/t\ge\phi(R)/R`$ by the Poisson formula. For $`t>R`$ subtract the formulas at $`R`$ and $`t`$. In scaled coordinates the difference kernel is at most one up to $`u=1`$ and at most $`(t/R)^2 u^{-4}`$ beyond. The bound on the real part up to one from the window argument gives

```math
                   n-\phi(t)/t\le C_\alpha(d+d^3 t^2).
```

As before one can first tilt away boundary roots, using a fixed fraction between $`1/2`$ and $`\alpha`$, then pass to the limit. Taking $`t\downarrow0`$ shows $`n-N/2\le C_\alpha d`$. For $`N\ge2n`$ the rest follows just as in Section 3. For $`N<2n`$ replace $`N`$ on the right of (3) by $`2n`$ and argue with zero surplus. This proves (5). $`\square`$

## 5. Known endpoints and comparison

The bound on the mean is also the [Erdős–Lax inequality applied at one](https://comptes-rendus.academie-sciences.fr/mathematique/item/10.5802/crmath.141.pdf#page=2). The unit-root variance endpoint is known, see [Hwang and Zacharovas, Lemma 2.5](https://arxiv.org/pdf/1301.2021#page=6) in their even-degree notation. The point of (1)–(2) is the full range of degrees **above** this endpoint. The sector and radius hypotheses in [Michelen and Sahasrabudhe](https://arxiv.org/pdf/2102.07699#page=3) differ from the disk restriction here.

One further elementary observation gives the sharp leading constant when $`0\le D=o(\sqrt n)`$. Define $`w_\zeta=(\zeta+1)/(\zeta-1)`$ for each root. Then $`\mathrm{Re}w_\zeta\ge0`$, $`\sum\mathrm{Re} w_\zeta=D`$ and $`4d^2=N-\sum\mathrm{Re}(w_\zeta^2)\ge N-D^2`$. Together with the binomial of degree $`\lceil2n\rceil`$ this gives optimal variance asymptotic to $`n/2`$. The intermediate estimates elsewhere give orders up to absolute factors.

The construction uses the classical connection between positive powers of polynomials and strict maximum modulus on the positive radius. Compare [De Angelis](https://vdeangel.xula.edu/Publications/asy.pdf) and [Michelen and Sahasrabudhe](https://discreteanalysisjournal.com/article/18560-a-characterization-of-polynomials-whose-high-powers-have-non-negative-coefficients). A qualitative result for a fixed polynomial does not by itself give the uniform power needed in [Section 6](BLOCKS.md#6-one-common-power-makes-all-coefficients-positive).
