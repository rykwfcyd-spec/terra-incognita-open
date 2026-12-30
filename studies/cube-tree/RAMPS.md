# Achieving the two-thirds exponent with an exact cap

[Lower bound](TRUNK.md) · [First construction](SWEEP.md)

## 1. Result and idea

Let $`m=2^{-n}\binom{n}{\lfloor n/2\rfloor}`$. For a fixed infinite regular tree of degree at least three, under the one-edge constraint and $`\max p\le m`$,

```math
                      \min\sum_v p(v)^2\asymp n^{-2/3}.                 \qquad\text{(1)}
```

The [lower bound](TRUNK.md) does not need a degree limit. The following construction uses just a main path with side paths. Its main part has $`O(n^{1/3})`$ vertices before a negligible tail. All side atoms are $`O(n^{-2/3})`$.

Near a layer at distance $`a=s\sqrt n`$ from the middle there is room for about $`s^2 m`$ extra probability per vertex. The [first counterexample](SWEEP.md) spends this on the edges of small rectangles. We will move an entire height of order $`s\sqrt n`$ in $`O(1/s^2)`$ steps by interpolating a boundary between heights. The next group of bits affects a boundary only where the preceding interpolation has left room to change it.

## 2. A family of heights

Use the signed layer $`x=W-k`$ on the positive side, with $`W`$ the total number of ones, $`k=\lfloor n/2\rfloor`$. For the other side flip all bits and take $`k=\lceil n/2\rceil`$. In either orientation use positive $`x`$. For one row fix

```math
 n^{-1/6}\le s\le n^{-1/12},\qquad H=\lfloor\epsilon s\sqrt n\rfloor,\qquad
 L=\left\lceil\log_2(1/(\eta s^2))\right\rceil ,
```

where $`\epsilon,\eta`$ are small positive constants fixed below. Allocate disjoint groups of

```math
                    n_i=\left\lceil\epsilon^2 s^2 n\,2^{i/2}\right\rceil
                    \qquad(1\le i\le L)
```

bits with counts $`Y_i`$. The total allocated is $`O(\epsilon^2 s n/\sqrt\eta+L)=o(n)`$. Bits may be reused in different rows. Write $`R_i=Y_i-\lfloor n_i/2\rfloor+\lfloor H/2\rfloor`$.

Start with two constant heights $`0,H`$. At stage $`i`$ insert between **each** consecutive pair $`F\le G`$ the pointwise median of $`F,G,R_i`$. After $`L`$ stages this gives $`2^L+1`$ functions in pointwise order. Each takes integer values from zero to $`H`$. Increasing one input bit increases each height by zero or one, so $`x-F`$ satisfies the one-edge constraint for every height $`F`$.

For any fixed consecutive pair at stage $`i`$, the event that they differ has probability at most $`C 2^{-i}`$. At each insertion the left pair can differ only if the preceding pair differs and $`R_i>0`$, the right only if it differs and $`R_i<H`$. Either new test is independent of preceding tests and costs at most

```math
               1/2+C(H+1)/\sqrt{n_i}\le 1/2+C'2^{-i/4}.
```

The product of the factors $`1+C''2^{-i/4}`$ is bounded. In particular, for the final pairs

```math
                           \Pr(F\lt G)\le C\eta s^2.                      \qquad\text{(2)}
```

For any final height $`F`$, the chance it changes upon flipping a given bit of group $`i`$ is at most $`C 2^{-(i-1)}`$. Indeed if the height already existed before that group, it does not change. Otherwise it lies between a fixed consecutive pair of stage $`i-1`$ independent of the bit, and when that pair coincides it cannot change. Thus

```math
          \sum_{b\ \mathrm{allocated}}\Pr(F(X)\ne F(X^{(b)}))
                     \le C \sum_i n_i 2^{-i}\le C'\epsilon^2 s^2 n.    \qquad\text{(3)}
```

## 3. Cost of a tilted layer

For every such height and integer $`u\ge2`$,

```math
                    \Pr(x-F=u)\le \Pr(x=u)+C\epsilon^2 s^2 m .       \qquad\text{(4)}
```

To see this, write $`Y=\sum Y_i`$ and $`p_j`$ for the binomial probabilities of the remaining count, extended by zero. They are bounded by $`C/\sqrt n`$, and the consecutive second differences by $`C n^{-3/2}`$. For example, by Fourier inversion the latter bound follows by integrating $`C\theta^2|\cos(\theta/2)|^{n/2}`$ on $`[-\pi,\pi]`$. Write $`\Delta p_j=p_{j+1}-p_j`$. At $`j=k+u-Y`$ we have

```math
        \Pr(x-F=u)=\mathbb E p_{j+F}
            \le\mathbb E p_j+\mathbb E[F\Delta p_j]+C H^2 n^{-3/2}.
```

Now $`\mathbb E\Delta p_j=\Pr(x=u+1)-\Pr(x=u)\le0`$ and $`F\ge0`$. The covariance of $`F`$ with $`\Delta p_j`$ is bounded in absolute value by $`C n^{-3/2}`$ times (3). Indeed expose the allocated bits in any fixed order. The covariance is the sum of products of corresponding martingale differences in expectation. For $`\Delta p_j`$ each difference is bounded by $`C n^{-3/2}`$ by the second difference estimate. For $`F`$ its expected absolute value is at most the probability of a change when flipping that bit, by coupling the remaining bits identically. This proves (4).

## 4. Turning the heights into a tree

Map $`W=\lfloor n/2\rfloor`$ to the root. On each side map successive layers $`1\le x<a_0=\lceil n^{1/3}\rceil`$ to their own main vertices. Begin a row with unassigned set $`\{x\ge a\}`$, initially $`a=a_0`$. Use $`s=\min(a/\sqrt n,n^{-1/12})`$. Set $`u=a`$ and go through the consecutive final height pairs $`F,G`$ in order. At each step the unassigned set is $`A=\{x-F\ge u\}`$. Take

```math
           A'=\{x-G\ge u+1\},\qquad
           D=\{x-F\ge u+1,\ x-G\le u-1\}.
```

Send $`Z=A\setminus(A'\cup D)`$ to a new main vertex $`v`$. Send $`D`$ to a fresh path attached to $`v`$, at distance

```math
                          \min(x-F-u,u-x+G)
```

from $`v`$. Continue with $`A'`$ and increase $`u`$ by one. At the end of the row the next threshold is $`a+2^L+H`$ since the last height is constant $`H`$. End the rows once the next threshold is at least $`4\sqrt{n\log n}`$, and use the ordinary layer path on the rest.

As $`x-F,x-G`$ are nonexpanding and $`F\le G`$, both $`D,A'`$ are at least two steps from the complement of $`A`$, and at least two from one another. The distance on $`D`$ is nonexpanding and equals one on its inner boundary. This proves the edge condition by induction, including row changes.

The main vertex receives only $`x-F=u`$ and possibly some of $`x-G=u`$ where $`F<G`$. The second contribution is at most $`C\eta s^2 m`$ by (2), conditioning on the allocated bits. Every side vertex likewise has at most $`C\eta s^2 m`$ mass, using its two possible level conditions. By the binomial ratio bound in [the first construction](SWEEP.md#1-two-coordinates), $`\Pr(x=u)\le m-c s^2 m`$ for $`u\ge a`$. Choose $`\epsilon,\eta`$ so that $`C(\eta+\epsilon^2)<c`$ in this comparison with (4). All estimates used absolute constants for sufficiently large $`n`$ after fixing these parameters. This proves the exact cap. In particular side masses are at most $`C n^{-2/3}`$ since $`s^2\le n^{-1/6}`$.

## 5. Counting main vertices

Until $`a`$ reaches $`n^{5/12}`$ the threshold grows by at least a fixed positive proportion in each row, and the row uses $`O(n/a^2)`$ main vertices. The geometric sum is $`O(n^{1/3})`$. Subsequently the threshold grows by at least $`c n^{5/12}`$ per row and each row uses at most $`C n^{1/6}`$ main vertices. This contributes $`O(n^{1/4}\sqrt{\log n})`$. Including the initial ordinary layers, the main vertices before the far tail contribute $`O(n^{1/3}m^2)`$ to the sum of squares. The tail has mass $`O(n^{-2})`$ by Hoeffding, and the side paths contribute at most the largest side mass. This proves (1). $`\square`$
