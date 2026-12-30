# A covering theorem for near-minimal large neighborhoods

[The question](https://mathoverflow.net/questions/391380/a-robust-version-of-harpers-theorem)

## 1. Statement

Work in $`\{0,1\}^n`$ with Hamming distance. Let $`B(j)`$ denote the number of points in a closed ball of integer radius $`j`$, zero for $`j<0`$. For a nonempty set $`S`$, let $`R`$ be the least $`j`$ with $`B(j)\ge |S|`$. Write $`N_r(S)`$ for the closed $`r`$-neighborhood and $`V(k,r)`$ for the smallest size of such a neighborhood among sets of size $`k`$. Use natural logs, and fix $`\rho,\sigma>0`$. Assume

```math
       r\ge\rho n,\quad |N_r(S)|\le 2^{(1-\sigma)n},\qquad
       d=\log\frac{|N_r(S)|}{V(|S|,r)}+\log(n+1).
```

For any $`0<\varepsilon\le1/2`$ set $`D=d+\log(1/\varepsilon)`$. The constants below may depend on $`\rho,\sigma`$. A fraction at least $`1-\varepsilon`$ of $`S`$ can be covered

* by at most $`\exp(CD)`$ balls of radius $`R+CD`$,
* by at most $`\exp(C D\log(e n/D))`$ balls of radius **exactly** $`R`$ when $`D\le n`$,
* by at most $`\exp(C_\kappa D)`$ balls of radius **exactly** $`R`$ if $`|S|\ge 2^{\kappa n}`$ for fixed $`\kappa>0`$.

Round radius allowances up. For $`D>n`$ the trivial covering point by point costs $`\exp(O(D))`$. [Examples](LIMITS.md) distinguish the three guarantees and rule out covering every point in general.

In particular, the answer to [Milovanov's 2021 question](https://mathoverflow.net/questions/391380/a-robust-version-of-harpers-theorem) is **yes**. Even if the neighborhood ratio is $`\exp(o(n))`$, one can take $`\varepsilon=1/n`$ and the original radius, using $`\exp(o(n))`$ balls. For polynomial ratios and $`\varepsilon=1/n`$ one can always use polynomially many balls by adding $`O(\log n)`$ to the radius. Positive entropy rate allows both polynomial count and zero enlargement.

## 2. Two classical estimates

[Harper's vertex theorem for all neighborhoods, as stated by Räty](https://arxiv.org/pdf/1806.11061#page=2), compares with the initial segment in simplicial order. Such a segment of size $`|S|`$ is between consecutive complete balls. Thus

```math
                 B(R+r-1)\le V(|S|,r)\le B(R+r).
```

For $`R=0`$ use the singleton directly. Write $`h(u)=-u\log u-(1-u)\log(1-u)`$, with $`0\log 0=0`$. For $`0\le j\le n/2`$,

```math
                 e^{n h(j/n)}/(n+1)\le B(j)\le e^{n h(j/n)}.
```

Indeed use the most likely level under independent bits of parameter $`j/n`$ for the lower bound, and the minimum individual probability up to that level for the upper bound.

For large $`n`$ the neighborhood size assumption implies $`R+r\le (1/2-c)n`$ for some $`c>0`$. Write $`p\in[0,1/2]`$ for the solution of $`n h(p)=\log|S|`$. Since $`h'`$ is bounded below by a positive constant up to $`1/2-c`$, the estimates yield

```math
                            np\le R\le np+C\log(n+1).                 \qquad\text{(1)}
```

For every $`0\le j\le r`$ the least radius $`R_j`$ accommodating $`|N_j(S)|`$ points satisfies

```math
                            R_j\le np+j+C d.                           \qquad\text{(2)}
```

Indeed $`B(R_j+r-j-1)\le |N_r(S)|`$ by applying Harper to $`N_j(S)`$. Compare this with $`e^d B(R+r)`$ and use the same derivative bound since both radii stay away from the middle. If the left radius is negative the result is immediate. Consequently for any $`q`$ in a compact subinterval of $`(0,1/2)`$ and $`s=h'(q)`$, the tangent to $`h`$ gives

```math
             \log|N_j(S)|\le n h(q)+s(j-n(q-p))+C d.                 \qquad\text{(3)}
```

The constant can depend on the compact interval.

## 3. One ball with appreciable mass

The central step is

```math
        \max_z \frac{|S\cap B(z,R+C d)|}{|S|}\ge\exp(-C d),            \qquad\text{(4)}
```

where $`B(z,l)`$ is a ball as a set. The singleton case is immediate. Here is a guide to the argument for larger sets.

1. [Move bits toward their conditional minority](MOVE.md) while charging for each change. The entropy of the resulting string $`Y`$ is bounded from above by (3). Near equality controls the cumulative error in predicting the bias and orientation of a bit, in any fixed ordering.
2. [Compare that observation with erasing bits](ERASURE.md). For a random split of the coordinates the mutual information of the original blocks is at most $`C d\,h'(p)`$. Reporting the changed version of one block reduces the bound to $`C d`$. The latter estimate matters when $`p`$ is small.
3. [Construct a random center](CENTER.md) of mutual information at most $`C d`$ with the input and expected distance at most $`np+C d`$. Comparing its joint law with the independent product law proves (4).

These three steps use no covering assertion from this section other than the elementary bound (3).

## 4. Covering the required fraction

While the remainder $`T`$ has size at least $`\varepsilon |S|`$, it satisfies the same neighborhood hypotheses. If $`R'`$ is the least radius for $`|T|`$, then $`R'\le R`$ and

```math
               R-R'\le C(\log(n+1)+\log(1/\varepsilon))
```

by (1) and the derivative bound. Since $`R'+r\ge\rho n`$ and $`R+r`$ stays away from the middle,

```math
 \log\frac{|N_r(T)|}{V(|T|,r)}
        \le d+\log\frac{B(R+r)}{B(R'+r-1)}\le C D .
```

The last comparison uses the bounded derivative of $`h`$ in this range, or consecutive binomial ratios. Thus (4) removes at least a fraction $`e^{-C D}`$ of the current remainder using one ball of radius at most $`R+CD`$. At most $`\exp(C'D)`$ steps suffice, by geometric decrease.

For radius exactly $`R`$, any ball of radius $`R+l`$ can be covered using centers obtained by changing up to $`l`$ coordinates of the original center. Move towards each point outside radius $`R`$ until it is within distance $`R`$. For $`l=\lceil CD\rceil`$ this costs at most $`\exp(O(D\log(e n/D)))`$ per ball if $`D\le n`$, using $`2^n`$ when $`l>n/2`$.

Finally, if $`|S|\ge 2^{\kappa n}`$ then $`R\ge c_\kappa n`$. Suppose $`l\le R/2`$, since otherwise $`\exp(O_\kappa(D))`$ already covers the cube. Keep the original center and select other centers by flipping a uniform $`l`$-subset. For a point at distance in $`(R,R+l]`$ the chance that all flips are toward it is at least $`(R/(2n))^l`$. Among $`C n(2n/R)^l`$ independent trials there is a choice covering all such points, by a union bound over at most $`2^n`$ points. This gives the asserted polynomial dependence. $`\square`$
