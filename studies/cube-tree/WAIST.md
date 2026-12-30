# A sharp bound for a separator with any number of sides

[Equality shapes](SHAPE.md) · [Other entropy orders](PROOF.md)

## 1. Exact statement

In the binary $`n`$-cube $`Q_n`$, delete any set $`Z`$ so that **each** remaining component has at most $`2^{n-1}`$ vertices. Write $`N_r`$ for closed Hamming neighborhoods and $`k=\lfloor n/2\rfloor`$. Then simultaneously for all integers $`r\ge0`$,

```math
                 |N_r(Z)|\ \ge\ \sum_{i=k-r}^{k+r}\binom ni .               \qquad\text{(1)}
```

Use zero outside the range of binomial coefficients. The layer of weight $`k`$ attains all the bounds. No grouping of the remaining components into two sides of equal size is assumed.

In particular, for any map from $`Q_n`$ to the vertices of **any tree** that takes edges to edges or points, choose a median $`o`$ of the output law. Every component after deleting the fiber $`Z=f^{-1}(o)`$ maps into a single branch of mass at most $`1/2`$. Thus (1) holds for that fiber. It also bounds from below the number of inputs mapping within $`r`$ edges of $`o`$. For any target containing a path of length $`n`$, the smallest possible maximum fiber size is exactly $`\binom nk`$ by the Hamming weight map. Hence

```math
                         C_\infty(n)=n\log 2-\log\binom nk.                \qquad\text{(2)}
```

## 2. A binomial polygon for many colors

Use normalized mass throughout. Allow as many colors as desired, requiring only that adjacent surviving vertices have the same color. Write $`z`$ for the mass deleted, $`a_i`$ for each surviving color mass, and define

```math
          w_i=a_i+z/2,\qquad w=\max(1/2,\max_i w_i).
```

At most one $`w_i`$ exceeds $`1/2`$, since $`w_i+w_j\le1`$ for different colors. A palette can include unused colors.

Write $`m_l=2^{-n}\binom nl`$, $`V_l=\sum_{i\le l}m_i`$, and $`x_l=V_{l-1}+m_l/2`$. Let $`F_n`$ be the polygon joining

```math
               (0,0),\quad (x_l,m_l)\quad (0\le l\le n),\quad (1,0).
```

It is symmetric and concave. The slopes joining consecutive levels are $`2(n-2l-1)/(n+1)`$, with endpoint slopes $`2,-2`$. Its maximum is $`m_k`$. The key inequality is

```math
                                   z\ge F_n(w).                            \qquad\text{(3)}
```

First note the identity, for $`y=F_n(x)`$ and $`n\ge1`$,

```math
            y=\tfrac12\big[F_{n-1}(x-y/2)+F_{n-1}(x+y/2)\big].             \qquad\text{(4)}
```

Indeed at knot $`l`$ the two arguments are exactly the preceding dimension's knots $`l-1,l`$, interpreting a missing knot as the relevant endpoint. This is Pascal's rule, since $`x_l\pm m_l/2`$ are the endpoints of the probability interval of level $`l`$. The heights also average by that rule. Between knots each argument stays on one segment, proving the identity there.

For (3) induct on dimension. A single vertex in dimension zero has either $`z=1,w=1/2`$ or $`z=0,w=1`$. Split along any coordinate into equal faces $`b=0,1`$, using subscripts $`b`$ for conditional quantities and $`w_{i,b}=a_{i,b}+z_b/2`$. Opposite surviving points across the split must agree in color, so $`a_{i,0}-a_{i,1}\le z_1`$ and the reverse difference is at most $`z_0`$. It follows that

```math
                |w_{i,0}-w_{i,1}|\le(z_0+z_1)/2=z .                      \qquad\text{(5)}
```

Suppose $`z<F_n(w)`$. If $`w>1/2`$ choose its color $`i`$. Its two values are $`w\pm\delta`$ with $`0\le\delta\le z/2`$. Each face satisfies $`w_b\le\max(w_{i,b},1-w_{i,b})`$, by the pairwise sum bound. By induction, symmetry and concavity,

```math
 z\ge\tfrac12\sum_{b=0}^1 F_{n-1}(w_{i,b})
   \ge \tfrac12\sum_{\pm} F_{n-1}(w\pm F_n(w)/2)=F_n(w).
```

For $`w=1/2`$ every $`w_b`$ is at most $`1/2+z/2`$ by (5). Thus $`z\ge F_{n-1}(1/2+z/2)\ge F_n(1/2)`$, again by (4). These contradictions prove (3).

## 3. The middle levels

Suppose $`a_i\le1/2`$ for every color. If $`n=2k+1`$ and $`z<m_k`$, then $`w\le 1/2+z/2`$ lies on the plateau of $`F_n`$. This contradicts (3). If $`n=2k`$ and all $`a_i\le V_{k-1}=(1-m_k)/2`$, the same supposition forces $`w=1/2`$, again impossible. Thus $`z\ge m_k`$ in these cases.

We recall how to enlarge this to all radii. By [Harper's theorem and its iteration](https://arxiv.org/pdf/1806.11061#page=2), for a given size, an initial segment in increasing simplicial order minimizes every neighborhood. It also maximizes every interior

```math
                         A^{-r}=Q_n\setminus N_r(A^c)
```

because complementing all bits takes the complement of an initial segment to an initial segment. In this order a partial layer starts with sets containing coordinate one.

On $`[0,V_k]`$ let $`P_r`$ interpolate linearly between $`(0,0)`$ and the points $`(V_l,V_{l-r})`$ for $`0\le l\le k`$. It is increasing in the weak sense and convex, since $`m_{l-r}/m_l`$ increases with $`l`$. Any color of mass $`a\le V_k`$ satisfies $`\mu(A^{-r})\le P_r(a)`$. Indeed take the extremal initial segment. If its last layer $`l`$ has fraction $`\theta`$, a point at level $`l-r`$ survives only when **all** its $`l`$-supersets are selected. Double counting shows that at most fraction $`\theta`$ survives there, and higher levels cannot survive. The assertion also holds when $`l<r`$.

The complement of $`N_r(Z)`$ is the disjoint union of the color interiors. A ball avoiding deletion has only one color by connectedness. Summing the convex bounds is maximized by packing the available mass into the largest permitted sizes first. This follows by transferring mass between any two partially filled entries towards the larger one until one is zero or full.

* For $`n=2k+1`$, the cap is $`V_k=1/2`$ and the total is at most $`V_k+V_{k-1}`$. The resulting upper bound outside the neighborhood is $`V_{k-r}+V_{k-1-r}`$.
* For $`n=2k`$ with all $`a_i\le V_{k-1}`$, the total is at most $`2V_{k-1}`$. The resulting bound is $`2V_{k-1-r}`$.

Both give (1).

## 4. The exceptional half layer

Let $`n=2k`$ and suppose a color $`A`$ has $`V_{k-1}<\mu(A)\le1/2`$. Its entire outer vertex boundary is deleted. Thus

```math
                N_{r+1}(A)\setminus A^{-r}\subseteq N_r(Z).
```

For an inside point travel to the complement. For an outside point travel to $`A`$. In either case the crossing uses a deleted vertex within $`r`$ steps. Harper's theorem bounds the left side from below by its size for the initial segment of the same mass.

That segment consists of the levels below $`k`$ and a family $`\mathcal F`$ within the $`k`$-sets containing coordinate one, since at most half of level $`k`$ is added. If $`r\ge k`$ the shell fills the cube. Otherwise start from the shell for the complete levels below $`k`$, which is exactly the band in (1). Adding $`\mathcal F`$ gains its upper shadow on level $`k+r+1`$ and loses those points of level $`k-r`$ for which all $`k`$-supersets belong to $`\mathcal F`$. Each lost point must contain coordinate one, since otherwise a superset avoiding that coordinate exists.

Among sets containing coordinate one, the two levels in question have the same size,

```math
                      \binom{2k-1}{k+r}=\binom{2k-1}{k-r-1}.
```

Within these sets double counting shows that the fraction gained is at least the density of $`\mathcal F`$ in its level, and the fraction lost is at most that density. Thus the net change is nonnegative. This proves (1), including $`r=0`$, and finishes the argument. $`\square`$
