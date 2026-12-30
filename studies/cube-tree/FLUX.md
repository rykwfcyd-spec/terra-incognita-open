# A quantitative bound on the directions at a cube separator

[Sharp polygon inequality](WAIST.md) · [Using the estimate on a tree](TRUNK.md)

## 1. The estimate

Write $`S=\sum_{i=1}^n x_i`$ with independent uniform signs. Orient each edge upwards with increasing $`S`$. Fix $`s_0=0`$ in even dimension and either $`1`$ or $`-1`$ in odd dimension. Put

```math
   m=\Pr(S=s_0),\qquad b_0=\mathbf1_{\{S>s_0\}}+\tfrac12\mathbf1_{\{S=s_0\}} .
```

Partition the vertices into $`O,Z,F`$ with no edge from $`O`$ to $`F`$. Use $`b=\mathbf1_F+\tfrac12\mathbf1_Z`$, $`D=\{b\ne b_0\}`$, $`\delta=\mu(D)`$ and

```math
        r=\mathbb E[(S-s_0)(b_0-b)]/\sqrt n
          =\mathbb E[|S-s_0|\,|b_0-b|]/\sqrt n .
```

If $`\mu(Z)\le (1+\gamma)m`$ with $`\gamma\ge0`$, then

```math
                 r\le C(\delta^2+\gamma+1/n).                         \qquad\text{(1)}
```

In particular the normalized number of errors in the directions at $`Z`$ satisfies

```math
 \frac1{2^n}\sum_{z\in Z}
   \big(|\{\text{up neighbors outside }F\}|+
        |\{\text{down neighbors outside }O\}|\big)
             \le C n m(\delta^2+\gamma+1/n).                           \qquad\text{(2)}
```

This is local to a **specified** middle layer. We do not assume monotonicity or a constant number of components.

Indeed $`2\mathbb E[S b]`$ is the sum over upward edges of twice the increment of $`b`$, divided by $`2^n`$. Only edges meeting $`Z`$ contribute. The ideal total is $`n\mu(Z)`$, counting edges inside $`Z`$ twice, once at each end. Each wrong direction in (2) costs at least one from this ideal. For $`b_0`$ the ideal $`n m`$ is attained. Hence (1) gives (2) using $`2\sqrt n\, r+2\delta`$ for the possible loss and $`m\asymp n^{-1/2}`$.

## 2. Looking at a random face

Fix a sufficiently small absolute $`\lambda>0`$. Reveal a uniformly chosen set $`J`$ of $`q=\lfloor\lambda n\rfloor`$ coordinates and their values. Put $`M=n-q`$, $`K=\sum_{i\in J}x_i`$, and let $`\mathbb E_J`$ denote conditional expectation given the revealed data. Write $`p_0=\mathbb E_J b_0`$ and $`u=\mathbb E_J(b_0-b)`$. On the remaining cube $`p_0`$ is a knot $`x_l`$ of the [binomial polygon](WAIST.md#2-a-binomial-polygon-for-many-colors) $`F_M`$, with $`l=(K+M-s_0)/2`$ counting negative bits. Consequently

```math
     (1+\gamma)m\ge \mathbb E F_M(p_0-u),\qquad \mathbb E F_M(p_0)=m.
```

The first inequality is the two-color case of the polygon bound applied on each face. Its argument is $`p_0-u`$ by symmetry about $`1/2`$.

We need the following lower tangent estimate with an error term,

```math
 F_M(p_0-u)\ge F_M(p_0)+\frac{2(K-s_0)}{M+1}u
       -C|u|/n-\frac{C}{\sqrt n} e^{C_0 K^2/n} u^2 .                  \qquad\text{(3)}
```

The mean of the slopes at the knot is $`-2(2l-M)/(M+1)`$ and successive slopes differ by $`4/(M+1)`$. For $`\lambda\le1/8`$ the knots with indices within $`\lfloor\sqrt n\rfloor`$ of $`l`$ have gaps at least $`c n^{-1/2}e^{-C K^2/n}`$ by Stirling, for all sufficiently large $`n`$. Over this interval the number of slopes crossed is at most $`1+C|u|\sqrt n\,e^{C K^2/n}`$, proving (3) there. Outside it $`|u|\ge c e^{-C K^2/n}`$, so use $`F_M\ge0`$, $`F_M(p_0)\le C/\sqrt n`$ and enlarge $`C_0`$ to absorb the linear term as well. Constants here are independent of $`\lambda\le1/8`$.

Since $`\mathbb E K u=(q/n)\mathbb E[S(b_0-b)]`$ by sampling coordinates uniformly, taking expectations in (3) gives

```math
          r\le C_\lambda\left(\gamma+\delta/\sqrt n+
                          \mathbb E[e^{C_0 K^2/n}u^2]\right).         \qquad\text{(4)}
```

It remains to bound this last term without losing a power of $`\delta`$.

## 3. Restrict first to a larger face of revealed coordinates

Let $`E\subseteq\{|S-s_0|\le h\sqrt n\}`$, $`h\ge n^{-1/2}`$, with $`\mu(E)=a`$. Write $`u_E=\mathbb E_J\mathbf1_E`$. We claim

```math
        \left(\mathbb E[e^{C_0 K^2/n} u_E^2]\right)^{1/2}
                             \le C h^{2/5}a^{3/5}.                   \qquad\text{(5)}
```

Choose $`\lambda`$ small enough that $`\mathbb E e^{5 C_0 K^2/n}`$ is bounded by the sign tail bound, and $`q/\lfloor n/2\rfloor\le1/3`$.

To sample $`J`$, first select a uniform set $`L`$ of $`\lfloor n/2\rfloor`$ coordinates, then a uniform $`q`$-subset within it. For fixed $`L`$ use $`g=\mathbb E_L\mathbf1_E`$, a function of the $`L`$ bits with mean $`a`$ and $`0\le g\le C h`$ since the remaining binomial masses are $`O(n^{-1/2})`$. In the orthonormal expansion into products of signs, conditioning on $`J`$ keeps only products supported in $`J`$. A product on $`j`$ coordinates survives with probability at most $`3^{-j}`$. Thus

```math
        \mathbb E u_E^2\le \|T_{1/\sqrt3}g\|_2^2
                      \le\|g\|_{4/3}^2\le C h^{1/2} a^{3/2}
```

where the first expectation can be taken conditionally on the choice of $`L`$ and $`T_\rho`$ multiplies degree $`j`$ by $`\rho^j`$.

For completeness, the middle inequality is the dual of the classical [Bonami inequality](https://www.cs.cmu.edu/~odonnell/papers/Analysis-of-Boolean-Functions-by-Ryan-ODonnell.pdf#page=250) in its noise operator form. In one bit $`\mathbb E(v+x w/\sqrt3)^4\le(v^2+w^2)^2`$. For functions on more bits write $`f=f_0+x f_1`$ in the last bit. Apply the one-bit inequality to the noised $`f_0,f_1`$, then the triangle inequality in $`L^2`$ to the sum of their squares. Induction gives $`\|T_{1/\sqrt3}f\|_4^2\le\|f_0\|_2^2+\|f_1\|_2^2=\|f\|_2^2`$. The operator is self-adjoint. Finally $`u_E\le C h`$, so Hölder with exponents $`5,5/4`$ yields

```math
      \mathbb E e^{C_0 K^2/n}u_E^2\le C\big((C h)^{1/2}\mathbb E u_E^2\big)^{4/5}
                               \le C h^{4/5}a^{6/5},
```

as claimed.

## 4. Closing the estimate

Take $`b_*=\delta+n^{-1/2}`$ and $`h=b_*+r/b_*`$. Split $`D`$ into the band of width $`h\sqrt n`$ in (5) and the successive doubled bands. At scale $`2^j h`$ for $`j\ge1`$, the mass is at most $`4 r/(2^j h)\le4 b_*2^{-j}`$ because $`|b_0-b|\ge1/2`$ on $`D`$. The first band has mass at most $`b_*`$. Using $`|u|\le\mathbb E_J\mathbf1_D`$ and the triangle inequality in the weighted $`L^2`$ norm, (5) gives

```math
          \left(\mathbb E e^{C_0 K^2/n}u^2\right)^{1/2}
           \le C h^{2/5}b_*^{3/5}\sum_{j\ge0} 2^{-j/5}.
```

Consequently (4) gives $`r\le C(\gamma+b_*^2+r^{4/5}b_*^{2/5})`$. Absorb the last term using Young's inequality. This proves (1), enlarging constants for bounded $`n`$. $`\square`$
