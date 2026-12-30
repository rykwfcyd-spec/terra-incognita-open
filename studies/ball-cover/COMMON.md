# An approximate common prediction gives a low-information center

[Sequential bound](MISTAKES.md) · [Dimension-free result](UNIFORM.md)

Use the input $`X`$, observation $`Y`$, predictions $`C=C(X)`$, and $`\widehat C=\widehat C(Y)`$ just constructed. We show there is a fixed center $`z`$ such that for an absolute multiple of $`d_0=1+\log A`$ (with constants depending on the neighborhood hypotheses),

```math
                \Pr\big(d_H(X,z)\le R+K d_0\big)\ge e^{-K d_0}.         \qquad\text{(1)}
```

## 1. Contraction with an additive error

For any finite $`V`$ generated from $`X`$ with randomness independent of the observation given $`X`$, the channel just constructed satisfies

```math
                         I(V;Y)\le (1-a/2) I(V;X)+O(d_0).             \qquad\text{(2)}
```

Indeed

```math
 I(V;Y_i\mid Y_{\lt i})\le I(X_{\lt i},V;Y_i\mid Y_{\lt i})
                       =J_i+ I(V;Y_i\mid X_{\lt i}).
```

Given the input past, $`Y_i`$ is obtained by keeping $`X_i`$ or replacing it with the fixed less probable bit, with replacement probability $`(v(U_i)-U_i)/(1-U_i)`$ independent of $`X_i`$. Revealing also the replacement coin can only increase information. On good pasts in [estimate (7)](MISTAKES.md#4-which-predictions-are-uncertain) the coefficient for retaining information is at most $`1-a/2`$. Bound each bad contribution by $`\log 2`$ times the probability of a bad past. Sum over $`i`$ using estimates (6) and (7). This is a direct conditional erasure comparison.

## 2. Avoiding the cost of specifying all the wrong positions

Send the vector of predictions $`C`$ through independent bit flips of probability $`1/4`$, producing $`V`$. These flips are independent of $`X,Y`$. Since the discrepancy of $`C`$ and $`\widehat C`$ has expectation $`O(d_0)`$ by [estimate (8)](MISTAKES.md#4-which-predictions-are-uncertain),

```math
                    I(X;V\mid Y)\le O(d_0).
```

To see this, compare the conditional law of $`V`$ given $`X,Y`$ with the product law of the same flips applied to $`\widehat C(Y)`$. The expected divergence is a constant times the expected Hamming discrepancy. It is the sum of the desired information and the nonnegative divergence of the conditional law given $`Y`$ from the comparison law. Thus by (2),

```math
          I(C;V)=I(X;V)=I(Y;V)+I(X;V\mid Y)\le (1-a/2)I(X;V)+O(d_0).
```

It follows that $`I(X;V)=O(d_0)`$.

Predict each $`C_i`$ by its more probable value $`T_i`$ given $`V_{<i}`$. If its conditional error is $`u\le1/2`$, the conditional entropy of $`V_i`$ is $`h(1/4+u/2)`$. By concavity $`h(1/4+u/2)-h(1/4)\ge 2u(\log2-h(1/4))`$. Summing shows

```math
                  \mathbb E d_H(C,T)\le K I(C;V)=O(d_0).
```

The center $`T=T(V)`$ therefore has $`I(X;T)=O(d_0)`$. Moreover

```math
         \mathbb E(d_H(X,T)-R)_+
                      \le\mathbb E(W-R)_++\mathbb E d_H(C,T)=O(d_0)
```

by [estimate (6)](MISTAKES.md#3-removing-the-cost-of-a-thin-shell). No list of the wrong positions needed to be transmitted.

## 3. A fixed center

With probability at least $`1/2`$, $`d_H(X,T)\le R+K d_0`$ for a fixed $`K`$. Under the product of the marginal laws of $`X,T`$ this event still has probability at least $`\exp(-K' d_0)`$ by binary data processing: for an event of probabilities $`p\ge1/2`$ and $`q`$, $`D_B(p\Vert q)\ge\tfrac12\log(1/q)-\log 2`$. The available divergence is just $`I(X;T)`$. Under the product law some fixed value of $`T`$ thus satisfies (1), enlarging $`K`$. $`\square`$
