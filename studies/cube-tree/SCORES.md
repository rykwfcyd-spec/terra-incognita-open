# Picking a direction with a protected prefix

[Main estimates](PROOF.md) · [Using several competitions](PREFIXES.md) · [One map for all orders](UNIVERSAL.md)

## 1. A map that respects every input edge

Use $`m`$ fair bits and choose $`M=2^k`$ candidate binary strings of length $`m`$. Index the candidates by the $`k`$-bit addresses of leaves in a rooted binary tree, which fits inside every regular tree of degree at least three. The score of a candidate is its number of agreements with the input. Let $`Z`$ be the greatest score, $`G`$ the gap between greatest and second greatest, counting ties, and $`W`$ the winning address with a fixed tie rule. Use a root path along $`W`$ up to depth

```math
                     \min\{k,\lfloor G/2\rfloor,(Z-z)_+\}
```

for an integer threshold $`z\ge0`$. Each score changes by at most one under a single bit flip. Thus the indicated depth changes by at most one. If the winning address changes, the two gaps are at most two and their sum at most two, by comparing the two winners. The two depths sum to at most one. So this is an admissible map even on inputs at a tie.

## 2. Rare deep outputs

Here $`m=n`$ and $`1\le k\le c_0 n`$ with $`c_0`$ a sufficiently small absolute constant. Choose the candidates independently and uniformly, with repetitions allowed. For any fixed input the scores are independent copies of $`B\sim\mathrm{Bin}(n,1/2)`$. Choose $`z`$ the least integer such that

```math
                   M\Pr(B\ge z)\le1/2.
```

Then $`n/2\le z\le n/2+C\sqrt{nk}`$ by the binomial tail bound, and $`M\Pr(B\ge z)\ge c`$ by minimality and the ratios of consecutive binomial masses in this range. All estimates are stated for sufficiently large $`n`$.

We claim

```math
              \Pr(B\ge z+2k)\ge
                 c\,\Pr(B\ge z)\exp(-C k^{3/2}/\sqrt n).           \qquad\text{(1)}
```

Take a sufficiently large constant $`A`$ so the portion of the tail beyond $`n/2+A\sqrt{nk}`$ is at most half of $`\Pr(B\ge z)`$, by its lower bound $`c/M`$ and Hoeffding's inequality. For each $`j`$ in the retained tail,

```math
 \frac{\Pr(B=j+2k)}{\Pr(B=j)}
       =\prod_{i=1}^{2k}\frac{n-j-i+1}{j+i}
          \ge\exp(-C k(\sqrt{nk}+2k)/n).
```

Choose $`c_0`$ small enough to keep all shifted indices below $`3n/4`$. The stated estimate follows by summation.

The chance over codebooks that one candidate scores at least $`z+2k`$ and all others below $`z`$ is at least $`c\exp(-C k^{3/2}/\sqrt n)`$ by (1) and independence. On this event the output reaches a leaf. Averaging over inputs produces a fixed codebook with at least this probability of reaching a leaf. For **any** codebook, the mass of each leaf is at most $`\Pr(B\ge z)\le1/M`$, since its own fixed candidate must pass the threshold. This proves the [lower tail example for large information](PROOF.md#2-from-the-upper-information-tail-to-1).

## 3. Competitions with a small chance of a close finish

We also need a different property of a codebook, this time **without** a score threshold. For $`1\le k\le c_0 m`$ one can choose a fixed book so that

```math
 \max_w\Pr(W=w)\le C e^{-c k},\qquad
 \Pr(G\le h)\le C k\sqrt{k/m}\,(1+h/k)^{5/4}\quad(h\ge0).             \qquad\text{(2)}
```

All probabilities in (2) are over the fair input alone. Constants are absolute.

For the first property take the least threshold $`z`$ with $`\Pr(B\ge z)\le M^{-1/2}`$ now using $`m`$ trials. The lower bound by a constant times $`M^{-1/2}`$ holds as before, adjusting for small $`k`$. In a random book, the expected fraction of inputs with no candidate attaining this threshold is at most $`\exp(-c\sqrt M)`$. With probability at least $`3/4`$ that fraction is at most $`4\exp(-c\sqrt M)`$. Add this to the individual candidate bound $`M^{-1/2}`$.

For the gap bound let $`p_i=\Pr(B=i)`$, $`F_i=\Pr(B\le i)`$, $`p_i=0`$ outside the support. For an integer $`h\ge0`$ put $`t=h+1`$. With the book still random,

```math
 \Pr(G>h)\ \ge\ \sum_{i=0}^m M p_{i+t} F_i^{M-1}
      \ \ge\ \mathbb E\frac{p_{Z+t}}{p_Z}.
```

The first sum counts a winner of score $`i+t`$ with the rest at most $`i`$. The second inequality uses $`F_i^M-F_{i-1}^M\le M p_i F_i^{M-1}`$. For every $`0\le i\le m`$,

```math
          (1-p_{i+t}/p_i)_+
               \le C t\big((i-m/2)_++t\big)/m .
```

Indeed in the product of consecutive ratios replace any factor above one by one. Every positive loss on the remaining factors is at most $`C((i-m/2)_++t)/m`$, since the denominator of a factor below one is at least $`m/2`$. If $`i+t>m`$ the right side is at least one with a fixed choice of $`C`$. By a union bound on the binomial tails, $`\mathbb E(Z-m/2)_+\le C\sqrt{mk}`$. Hence

```math
                  \Pr(G\le h)\le C (h+1)\sqrt{k/m}.
```

Use the bound one for $`h+1>\sqrt m`$. Apply Markov's inequality to the random book's conditional small-gap probability at $`h=2^j k`$, $`j\ge0`$, with failure probabilities $`2^{-j/4-6}`$. Their sum is less than $`1/4`$. Outside their union the bound is $`C 2^{5j/4}k\sqrt{k/m}`$ at all these thresholds. Rounding up to one of them and intersecting with the first good event proves (2). $`\square`$
