# Limits of the covering assertion

[The theorem](PROOF.md)

The examples use the elementary ball estimates from [the proof](PROOF.md#2-two-classical-estimates). Write $`B_n(j)`$ for the size of a ball in $`n`$ bits. In each example the neighborhood radius is a positive fraction of $`n`$ and the neighborhood size stays below $`2^{0.99 n}`$ for large $`n`$.

## 1. Polynomial neighborhood cost can require more than polynomially many centers

Take $`M=\lfloor n/2\rfloor`$ and $`\log^2 n\le l=o(n)`$. Use all strings of weight exactly $`l`$ in the first $`M`$ bits, setting the others to zero. Set $`r=\lfloor n/10\rfloor`$, $`L=\log(n/l)`$ and let $`R`$ be the least radius for the size of this set. Then

```math
                  l-R\asymp l/L,\qquad
                  \log\frac{|N_r(S)|}{V(|S|,r)}\asymp l/L.            \qquad\text{(1)}
```

Indeed $`\log B_n(l)-\log\binom M l=\Theta(l)`$ by multiplying the ratios $`(n-i)/(M-i)`$ for $`0\le i<l`$ and comparing the last level with its ball by geometric summation. The change per level from $`\lfloor l/2\rfloor`$ to $`l`$ is $`L+O(1)`$ on the log scale. This puts $`R`$ in that interval and gives the first estimate. The enlarged set is contained in the ball of radius $`l+r`$ and includes a fraction tending to one of its last level. A uniform set of $`l+r`$ coordinates has at least $`l`$ in the first $`M`$ with probability tending to one, by the hypergeometric mean and variance. Choose $`l`$ of them to obtain a point of $`S`$ at distance $`r`$. Thus $`|N_r(S)|\asymp B_n(l+r)`$. Since $`V(|S|,r)`$ lies between $`B_n(R+r-1)`$ and $`B_n(R+r)`$, and the ratios of consecutive ball volumes are bounded above and away from one in this range, (1) follows.

Now let $`X`$ be uniform on $`S`$ and $`z`$ any center of weight $`w`$. To have $`d_H(X,z)\le l-g`$ one needs $`w\ge g`$ and at least $`w/2`$ of the center's ones among the $`l`$ ones of $`X`$. A union bound over subsets of its support gives

```math
                   \Pr(d_H(X,z)\le l-g)
                         \le 2^w (l/M)^{w/2}\le e^{-c g L}
                         \qquad(g>0).
```

This applies also to centers using bits outside the first $`M`$, since a specified subset containing such a bit has inclusion probability zero.

For radius $`R`$ or even $`R+(l-R)/2`$ a fixed positive covered fraction therefore requires $`\exp(\Omega(l))`$ balls. At fixed $`\varepsilon`$ the parameter $`D`$ of the theorem has order $`l/L`$, so $`D\log(e n/D)\asymp l`$. In particular $`l=\lceil\log^2 n\rceil`$ gives polynomial neighborhood ratio and a requirement of $`\exp(\Omega(\log^2 n))`$ balls. Even adding $`o(\log n)`$ to $`R`$ does not restore a polynomial bound. A single ball of radius $`l`$ contains all these points.

## 2. Many centers can also be necessary at positive rate

Take $`b\ge\log n`$, $`b=o(n)`$ and choose $`\lfloor e^b\rfloor`$ vertices at pairwise distances exceeding $`n/5`$. This is possible greedily since a ball of radius $`\lfloor n/5\rfloor`$ occupies an exponentially small fraction. Use as $`S`$ the union of balls of radius $`l=\lfloor n/50\rfloor`$ around these points, and take $`r=l`$. Even the enlarged balls are disjoint. The least radius $`R`$ for $`|S|`$ satisfies $`l\le R\le l+O(b)`$ by consecutive level ratios. We have $`V(|S|,r)\ge B_n(2l)`$, so $`D=O(b)`$ at fixed $`\varepsilon`$.

Any ball of radius $`R+o(n)`$ meets at most one original ball, since two such centers would be at distance at most $`2(l+R+o(n))<n/5`$. Covering half of $`S`$ takes at least $`\lfloor e^b\rfloor/2`$ balls. In particular even polynomial ratios need not give a bounded number of centers.

## 3. Almost all cannot be replaced by all

Keep $`l=r=\lfloor n/50\rfloor`$ and a single full ball of radius $`l`$. Add $`\lfloor e^{c n}\rfloor`$ individual points at pairwise distances exceeding $`n/5`$ and at the same separation from its center. Choose $`c>0`$ sufficiently small. The greedy packing still works, and $`R=l+1`$ since the added count is smaller than the next layer. Meanwhile

```math
        1\le\frac{|N_r(S)|}{V(|S|,r)}
                 \le 1+e^{cn}\frac{B_n(l)}{B_n(2l)}
                 \le 1+e^{-c'n}
```

for some $`c'>0`$, since $`h(2/50)>h(1/50)`$ and the minimum is at least $`B_n(2l)`$. Yet any ball of radius $`R+o(n)`$ contains at most one of the added points. Covering every point would require exponentially many balls. $`\square`$
