# Comparing a history-dependent observation with erasure

[Main result](PROOF.md) · [Entropy budget](MOVE.md) · [Selecting centers](CENTER.md)

We use the notation of the entropy budget. The comparison of contraction with a fixed erasure channel is classical, see [Polyanskiy and Wu, Section 6, Propositions 15 and 16](https://arxiv.org/pdf/1508.06025#page=18). Our observation depends on past input bits. We derive an additive error version and sum each error only once.

## 1. A comparison for one bit

Let $`V`$ be any function of the whole input $`X`$ and separate independent randomness, conditionally independent of the observation coins given $`X`$. There is a constant $`\theta\in(0,1)`$ such that, with $`\eta\le\min(\theta,C/L)`$, one has

```math
             I(V;Y_i\mid Y_{\lt i})
                     \le\eta I(V;X_i\mid Y_{\lt i})+C e_i .             \qquad\text{(1)}
```

This holds for every coordinate and order with the same constants.

Conditionally on $`Y_{<i}`$ relabel both bits so that $`\widehat M_i`$ is one. Put $`W=\Pr(X_i'=1\mid Y_{<i},V)`$ and $`T=\Pr(Y_i'=1\mid Y_{<i},V)`$. In the ideal orientation with $`U_i=p`$, the conditional output parameter as a function of the input parameter is

```math
                 z(w)=b_0+(1-b_0)w,\quad b_0=a/(1-p),\quad z(p)=q .
```

In general

```math
                              \mathbb E|T-z(W)|^2\le C e_i.           \qquad\text{(2)}
```

Indeed given $`X,Y_{<i},V`$, the actual probability of the relabeled one differs from $`z(X_i')`$ by at most $`C|U_i-p|+\mathbf1_{\{\widehat M_i\ne M_i\}}`$. This uses the uniform Lipschitz bound on $`b(u)`$ from [the coupling](MOVE.md#2-a-sequential-coupling-in-any-fixed-order) and independence of the fresh coin. Apply conditional Jensen and (4) there.

By joint convexity of relative entropy and then separately by (1) of [the scalar estimate](MOVE.md#1-a-scalar-inequality),

```math
           D_B(z(w)\Vert q)
                  \le \min(1-b_0,C/L)\,D_B(w\Vert p).
```

The first bound mixes both parameters with a deterministic one. For the second, $`D_B(t\Vert q)\le C(t-q)^2`$ uniformly because $`q`$ stays in a compact subinterval of $`(0,1)`$.

For any fixed $`\xi>0`$ and such $`q`$ we have

```math
              D_B(t\Vert q)\le (1+\xi)D_B(z\Vert q)+C_\xi|t-z|^2 .
```

Indeed $`\sqrt{D_B(t\Vert q)}`$ is Lipschitz on a uniform neighborhood of $`q`$ by Taylor expansion. Away from $`q`$, the fixed multiplicative allowance suffices when $`t,z`$ are close by compactness. For separated $`t,z`$ use boundedness. Choose $`\xi`$ with $`(1+\xi)(1-a)<1`$ and put $`\eta=(1+\xi)\min(1-b_0,C/L)`$. Since $`b_0\ge a`$, one may take a fixed $`\theta<1`$ at least $`\eta`$.

Now

```math
 \begin{aligned}
 I(V;Y_i\mid Y_{\lt i}) &\le \mathbb E D_B(T\Vert q)
                  \le \eta\,\mathbb E D_B(W\Vert p)+C e_i,
 \\ \mathbb E D_B(W\Vert p)&= I(V;X_i\mid Y_{\lt i})+\mathbb E D_B(P_i\Vert p).
 \end{aligned}
```

The last term is $`O(L e_i)`$ by (5) of [the budget](MOVE.md#3-recovering-the-less-probable-bit-from-the-changed-prefix). Multiplication by $`\eta\le C/L`$ proves (1).

## 2. A random set of coordinates retains little excess entropy

Let $`E_i`$ report $`X_i`$ with probability $`\theta`$, otherwise an erasure symbol, independently across positions and independently of everything else. Then

```math
 \begin{aligned}
 H(E_1,\ldots,E_n)
 &=\sum_i\big[H(E_{\ge i}\mid Y_{\lt i})-H(E_{>i}\mid Y_{\le i})\big]
 \\ &=\sum_i\big[H(E_i\mid Y_{\lt i})+
       I(Y_i;E_{>i}\mid Y_{\lt i})-I(E_i;E_{>i}\mid Y_{\lt i})\big].
 \end{aligned}
```

The difference of the two information terms is at most $`C e_i`$ by (1) with $`V=E_{>i}`$, since the second term equals $`\theta I(X_i;E_{>i}\mid Y_{<i})`$. Also $`H(E_i\mid Y_{<i})=h(\theta)+\theta H(X_i\mid Y_{<i})`$. By (3) and (5) of the budget, after subtracting the entropy $`nh(\theta)`$ of the erasure pattern,

```math
                  \mathbb E_J H(X_J)\le\theta H(X)+C L d,            \qquad\text{(3)}
```

where $`J`$ is the retained index set, and the entropy inside the expectation is for the indicated fixed indices.

Define $`f(k)`$ to be the average of $`H(X_A)`$ over uniform $`k`$-subsets and $`G(k)=f(k)-k h(p)`$. The increments of $`f`$ decrease: they are average conditional entropies of one bit given a uniform subset of the others, and conditioning on more bits can only reduce the average. Thus $`G`$ is concave with endpoints zero. By (3), $`\mathbb E G(|J|)\le C L d`$. A nonnegative concave function with zero endpoints is at least $`\min(k/n,1-k/n)`$ times its maximum at every $`k`$. The expected factor stays bounded below for fixed $`\theta\in(0,1)`$ and large $`n`$. Therefore

```math
                              0\le G(k)\le C L d                       \qquad\text{(4)}
```

for every $`k`$.

## 3. Reporting a changed block

For a fixed prefix $`A`$ and remaining indices $`B`$, apply (1) with $`V=X_B`$ throughout the prefix. By (5) of the budget and the chain rule,

```math
 \begin{aligned}
 I(X_B;Y_A)
 &\le \eta\sum_{i\in A} I(X_B;X_i\mid Y_{\lt i})+C d
 \\ &\le \eta\big[H(X_A)+C L d-H(X_A\mid X_B)\big]+C d
 \\ &\le (C/L) I(X_B;X_A)+C d .
 \end{aligned}
```

Indeed conditioning also on the true past makes the changed past redundant even given $`X_B`$. For a random permutation with prefix length $`k`$, the mean $`I(X_B;X_A)`$ equals $`G(k)+G(n-k)`$. By (4),

```math
                         \mathbb E_{\rm order} I(X_B;Y_A)\le C d .    \qquad\text{(5)}
```

The cancellation of $`L`$ is useful for sparse sets. The estimate applies in reverse order as well. $`\square`$
