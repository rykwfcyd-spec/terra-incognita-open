# A center that uses little information

[Covering theorem](PROOF.md) · [Changed bits](MOVE.md) · [Erasing bits](ERASURE.md)

## 1. Predicting either block from the other

Take an independent uniform ordering of the coordinates and a uniform cut $`k`$ between $`\lceil n/3\rceil`$ and $`\lfloor2n/3\rfloor`$. Let $`A`$ be the ordered prefix and $`B`$ the rest. Write $`P`$ for the ordering and cut. First work with them fixed.

Given the changed prefix $`Y_A`$ of [the sequential coupling](MOVE.md), predict every bit of $`X_B`$. For each $`i\in B`$ use the prediction opposite to $`\widehat M_i`$ computed as if $`i`$ were next. This is well defined since the joint law of $`X`$ and the changed prefix does not depend on the order of the future bits. Let $`c_B(Y_A)`$ be this vector of predictions. In the reverse order use a fresh coupling on the prefix consisting of $`B`$ in reverse, denoting its output by $`\widetilde Y_B`$, to form $`c_A(\widetilde Y_B)`$.

We claim, averaging over all the choices,

```math
       \mathbb E d_H(X_B,c_B(Y_A))+\mathbb E d_H(X_A,c_A(\widetilde Y_B))
                            \le np+C d .                             \qquad\text{(1)}
```

For the actual next bit $`i`$ after $`k`$ observations the error is at most $`\mathbb E U_i+C e_i`$ by [the orientation estimate](MOVE.md#3-recovering-the-less-probable-bit-from-the-changed-prefix). The identity

```math
           L(U_i-p)=h(U_i)-h(p)+D_B(U_i\Vert p)
```

bounds its excess over $`p`$, in expectation, by $`(\mathbb E h(U_i)-h(p))/L+C e_i`$. Conditional on the ordered prefix choices the next index in the random ordering is uniform on the rest. Thus averaging over orders at this $`k`$, multiply the next-bit estimate by $`n-k`$ to get the total excess for the suffix. The mean entropy difference in the numerator is $`G(k+1)-G(k)`$ in [the notation of the erasure proof](ERASURE.md#2-a-random-set-of-coordinates-retains-little-excess-entropy). Its positive part is at most $`C L d/n`$ by concavity, $`G(0)=0`$, $`k\ge n/3`$ and (4) there. Averaging $`e_i`$ over these cut positions costs at most $`C d/n`$ by the sum budget valid for each order. This proves an $`O(d)`$ bound on total excess. Reverse the argument for the other block to obtain (1).

## 2. Sampling the predictions again

It is important to control what a center reveals about **the whole input**. Using the two actual observations directly in a center could carry much more information than their usefulness for predicting the opposite blocks.

Given $`X`$ and $`P`$, sample $`U`$ with the conditional law of $`Y_A`$ given $`X_B,P`$, and independently sample $`V`$ with the conditional law of $`\widetilde Y_B`$ given $`X_A,P`$. Form the random center $`C_*=(c_A(V),c_B(U))`$, using the original coordinate positions. The pairs $`(X_B,U)`$ and $`(X_A,V)`$ retain the respective laws needed in (1), so $`\mathbb E d_H(X,C_*)\le np+C d`$. On the other hand, since $`P`$ is independent of $`X`$,

```math
 \begin{aligned}
 I(X;C_*)&\le I(X;U,V\mid P)
 \\ &\le I(X;U\mid P)+I(X;V\mid P)
 \\ &= I(X_B;Y_A\mid P)+I(X_A;\widetilde Y_B\mid P)\le C d .
 \end{aligned}                                                       \qquad\text{(2)}
```

The middle inequality uses conditional independence of the two new draws given $`X,P`$. The last step is [the changed block estimate](ERASURE.md#3-reporting-a-changed-block).

## 3. Fixing a center

Let $`\mathbb P`$ be the joint law of $`X,C_*`$ and $`\mathbb Q`$ the product of its marginals. Write $`T=d_H(X,C_*)`$. Under $`\mathbb Q`$, for $`t>0`$,

```math
                 \Pr_{\mathbb Q}(T\le np-t)
                     \le B(\lfloor np-t\rfloor)/|S|\le e^{-L t}
```

by the ball count and the tangent to $`h`$ at $`p`$. Hence $`\mathbb E_{\mathbb Q}\exp(L(np-T)_+/2)\le2`$. The entropy inequality $`\mathbb E_{\mathbb P} f\le D(\mathbb P\Vert\mathbb Q)+\log\mathbb E_{\mathbb Q} e^f`$, obtained by Jensen applied to the density ratio, and (2) give $`\mathbb E_{\mathbb P}(np-T)_+\le C d/L`$. Together with (1) this gives $`\mathbb E_{\mathbb P}(T-np)_+\le C'd`$ since $`L`$ is bounded below.

Thus $`\mathbb P(T\le np+2C'd)\ge1/2`$. The same event has $`\mathbb Q`$-probability at least $`\exp(-C''d)`$ by the two-outcome divergence bound: if $`\mathbb P(E)\ge1/2`$, then $`D(\mathbb P\Vert\mathbb Q)\ge\frac12\log(1/\mathbb Q(E))-\log 2`$. Under $`\mathbb Q`$ the center is independent, so at least one fixed center covers this fraction. Since $`np\le R`$, this proves [the one-ball estimate](PROOF.md#3-one-ball-with-appreciable-mass). $`\square`$
