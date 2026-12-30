# The number of wrong sequential predictions

[Dimension-free covering result](UNIFORM.md) · [A center from common predictions](COMMON.md)

## 1. A sharper budget

Use $`S\subseteq\{0,1\}^n`$, $`r\ge\rho n`$, $`|N_r(S)|\le 2^{(1-\sigma)n}`$, $`R`$ the smallest radius for $`|S|`$ points and $`A=|N_r(S)|/V(|S|,r)`$. Put

```math
                 d_0=1+\log A,\qquad p=R/n,\qquad L=h'(p).
```

In this proof $`p`$ is defined by the **radius**. The earlier [entropy-rate argument](MOVE.md) used $`h(p)=\log |S|/n`$. We assume $`R\ge1`$ since a singleton is immediate. By the [ball estimates](PROOF.md#2-two-classical-estimates), $`R+r\le(1/2-c)n`$ with $`c>0`$, for all sufficiently large $`n`$. In particular $`L`$ has a positive lower bound.

Take $`X`$ uniform on $`S`$ and any fixed ordering. At each position predict the more probable bit given the actual preceding inputs, breaking ties by a fixed rule. Let $`C_i`$ be this prediction and $`U_i`$ the conditional probability of getting it wrong. Write $`W`$ for the total number of errors. We prove

```math
                    \mathbb E|W-R|\le C d_0.                          \qquad\text{(1)}
```

We also produce a changed observation $`Y`$ such that all the predictions can be reproduced from its past with at most $`C d_0`$ expected discrepancies, and the observation contracts information up to an additive $`C d_0`$ as proved in [the next step](COMMON.md).

## 2. A weighted sum of neighborhood sizes

For $`0\le j\le r`$, let $`R_j`$ be the least radius accommodating $`|N_j(S)|`$. We have

```math
                           R_j\le R+j+C d_0 .                          \qquad\text{(2)}
```

Indeed Harper gives $`B(R_j+r-j-1)\le |N_r(S)|\le A B(R+r)`$ as in [the earlier argument](PROOF.md#2-two-classical-estimates). Both compared radii stay below $`(1/2-c)n`$ by the neighborhood size condition, reducing $`c`$ as needed. In this range the ratio of consecutive ball volumes is at least $`1+c'`$ by geometric summation of binomial masses. This proves (2) without a logarithmic loss.

Use the constants $`\beta,a`$ and functions $`v,\psi`$ in [the scalar inequality](MOVE.md#1-a-scalar-inequality) with the present $`p`$. Thus $`q=p+a`$ stays in a compact subinterval of $`(0,1/2)`$, $`s=h'(q)`$, $`v(u)=u+\min(\beta,(q-u)_+)`$ and $`a<\beta/2`$. For $`l=\lceil Cd_0\rceil`$ as in (2),

```math
 \begin{aligned}
  \sum_{y:\,d_H(y,S)\le r}e^{-s d_H(y,S)}
      &\le\sum_{j=0}^r e^{-s j}B(R+j+l)
 \\ &\le (1-e^{-s})^{-1} e^{s(R+l)}(1+e^{-s})^n .                  \qquad\text{(3)}
 \end{aligned}
```

The second bound sums by level $`i`$, where the contributing $`j`$ satisfy $`j\ge i-R-l`$.

Construct $`Y`$ by [the sequential coupling](MOVE.md#2-a-sequential-coupling-in-any-fixed-order) with these parameters. In other words, when $`X_i=C_i`$ change it to $`1-C_i`$ with probability $`(v(U_i)-U_i)/(1-U_i)`$ and otherwise leave it alone. Given $`X_{<i}`$ the probability that $`Y_i=1-C_i`$ is $`v(U_i)`$. The chance $`d_H(X,Y)>r`$ is exponentially small by the same conditional bound $`\beta<\rho/2`$.

By the entropy variational bound applied to the weights in (3),

```math
         H(Y)-s\mathbb E d_H(X,Y)
              \le n\log(1+e^{-s})+s R+C d_0 .
```

Indeed, condition on $`d_H(X,Y)\le r`$, use $`d_H(Y,S)\le d_H(X,Y)`$, and bound entropy on the exceptional event by $`n\log 2`$ and that of the event indicator by $`\log 2`$. Write

```math
          J_i=I(Y_i;X_{\lt i}\mid Y_{\lt i}),\qquad
          B_*=\sum_i \mathbb E D_B(v(U_i)\Vert q).
```

By the chain rule, $`H(Y)=\sum_i(\mathbb E h(v(U_i))+J_i)`$. Since $`h(v)-s v=\log(1+e^{-s})-D_B(v\Vert q)`$, we obtain

```math
                   s(\mathbb E W-R)+\sum_i J_i\le B_*+C d_0 .        \qquad\text{(4)}
```

## 3. Removing the cost of a thin shell

Write $`Z_i=\mathbf1_{\{X_i\ne C_i\}}`$. The map from $`X`$ to its mistakes is triangular and one-to-one: given the earlier bits and whether the prediction is right one knows the next bit. Thus $`Z`$ is uniform on $`|S|`$ strings, $`W`$ is its weight and the conditional probabilities of its ones are $`U_i`$. In particular

```math
                  \mathbb E(R-W)_+\le C
```

by summing $`B(R-j)/|S|`$ for $`j\ge1`$, using $`|S|>B(R-1)`$ and the consecutive volume ratios.

A direct comparison with independent bits of parameter $`p`$ would charge even a uniform complete sphere about $`\tfrac12\log R`$. Instead use a reference law $`\nu_\lambda`$ proportional to the independent law times

```math
                               e^{-\lambda|W-R|}
```

for a small fixed $`\lambda>0`$. This gives

```math
  D(P_Z\Vert \nu_\lambda)
           \le (L+\lambda)(\mathbb E W-R)+C_\lambda(1+L).              \qquad\text{(5)}
```

Indeed the exact expression for the divergence is

```math
 n h(p)-\log|S|+L(\mathbb E W-R)
       +\lambda\mathbb E|W-R|+\log\mathbb E_{\mathrm{Ber}(p)^n} e^{-\lambda|W-R|}.
```

Under the independent law every single level has mass at most $`C/\sqrt{R+1}`$ by Stirling and the mode formula. The last expectation is at most $`C_\lambda/\sqrt{R+1}`$. Conversely

```math
 |S|>\binom n{R-1}
        =\binom nR\frac{R}{n-R+1}
        \ge c\,\frac{e^{n h(p)-L}}{\sqrt{R+1}}
```

where $`|S|>B(R-1)`$ was used. These logarithmic factors cancel, and $`\mathbb E|W-R|=\mathbb E W-R+O(1)`$ as shown above.

Let $`p_i`$ denote the conditional parameter of bit $`i`$ under $`\nu_\lambda`$ given the same mistake prefix. Its log odds differ from those of $`p`$ by at most $`\lambda`$, since the two possible next bits change the tilt at every fixed suffix by a factor between $`e^{-\lambda}`$ and $`e^\lambda`$. Thus $`|D_B(u\Vert p_i)-D_B(u\Vert p)|\le\lambda`$.

The identity

```math
               \psi(u)=(s/L)D_B(u\Vert p)-D_B(v(u)\Vert q)
```

and [the scalar bound (2)](MOVE.md#1-a-scalar-inequality) give $`D_B(v(u)\Vert q)\le(1-c_1)(s/L)D_B(u\Vert p)`$ for some fixed $`c_1>0`$. When $`v(u)\ne q`$, $`|u-p|\ge a`$ and $`D_B(u\Vert p)\ge2a^2`$. Hence choosing $`\lambda`$ sufficiently small and applying the chain rule to (5),

```math
       B_*\le (1-c_1/2)(s/L)D(P_Z\Vert \nu_\lambda)
                         \le (1-c_2)s(\mathbb E W-R)+C .
```

Here $`L`$ is bounded below, so we can absorb the factor $`1+\lambda/L`$ into the strict margin. A negative $`\mathbb E W-R`$ is bounded in magnitude by a constant. Together with (4) this proves

```math
                 \mathbb E|W-R|+\sum_i J_i\le C d_0,\qquad
                   D(P_Z\Vert\nu_\lambda)\le C L d_0 .                \qquad\text{(6)}
```

## 4. Which predictions are uncertain?

Except on $`O(d_0)`$ positions in expectation we have $`|U_i-p|\le a/2`$. More explicitly,

```math
                 \sum_i\Pr(|U_i-p|>a/2)\le C d_0.                     \qquad\text{(7)}
```

Indeed on this event $`D_B(U_i\Vert p_i)\ge c L`$ by [the scalar bound (1)](MOVE.md#1-a-scalar-inequality) and the log odds comparison, reducing $`\lambda`$ further if necessary. Apply (6). On the remaining positions $`v(U_i)=q`$, and the change probability conditional on a correct prediction is at least $`a/2`$.

Let $`\widehat C_i`$ be the more probable bit of $`Y_i`$ given $`Y_{<i}`$. On these remaining positions its disagreement with $`C_i`$ requires a gap of at least $`1/2-q`$ between the parameters of $`Y_i`$ given the original past and given the changed past. The expected squared gap is at most $`J_i/2`$ by binary relative entropy. Consequently

```math
                        \mathbb E d_H(C,\widehat C)\le C' d_0.        \qquad\text{(8)}
```

The $`C`$ inside the distance denotes the whole vector of predictions. $`\square`$
