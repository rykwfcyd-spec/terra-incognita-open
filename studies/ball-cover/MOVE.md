# An entropy budget for changing bits

[Main result](PROOF.md) · [Comparison with erasures](ERASURE.md)

Take $`X`$ uniform on $`S`$ with $`|S|\ge2`$. Use the notation of [the volume estimates](PROOF.md#2-two-classical-estimates). Thus $`0<p\le p_*<1/2`$, $`h(p)=H(X)/n`$. Put $`L=h'(p)=\log((1-p)/p)`$, which has a positive lower bound but can grow. Write $`D_B(u\Vert p)`$ for relative entropy between Bernoulli laws of parameters $`u,p`$.

## 1. A scalar inequality

For all $`0\le w\le1`$,

```math
             c(w-p)^2\le D_B(w\Vert p)/L\le C .                        \qquad\text{(1)}
```

The upper bound follows by convexity from the endpoints. For $`p`$ bounded away from zero the lower bound follows from $`D_B(w\Vert p)\ge2(w-p)^2`$. For small $`p`$ and $`w\le\sqrt p`$, use the second derivative $`1/[w(1-w)]`$ on the interval between $`p,w`$, bounded below by $`1/\sqrt p`$. For $`w>\sqrt p`$, use $`D_B(w\Vert p)\ge w\log(w/p)-w\ge c w L`$ for sufficiently small $`p`$.

Choose a small constant $`0<\beta<\min(\rho/2,1/4)`$ and then a sufficiently small fixed $`a\in(0,\beta/2)`$ so $`q=p+a`$ stays in a compact subinterval of $`(0,1/2)`$. Put $`s=h'(q)`$ and

```math
            v=v(u)=u+\min(\beta,(q-u)_+),\qquad 0\le u\le1/2.
```

We will pay $`s`$ for each bit changed. The surplus

```math
   \psi(u)=h(v)-s(v-u)-h(q)+s a-\frac{s}{L}\big(h(u)-h(p)\big)
```

satisfies

```math
                        \psi(u)\ge c\, D_B(u\Vert p)/L .              \qquad\text{(2)}
```

For $`q-\beta\le u\le q`$, the left side is exactly $`(s/L) D_B(u\Vert p)`$. For $`u\ge q`$ it increases with $`u`$, since $`s<L`$, and its value at $`q`$ is bounded below by a positive constant by (1). Use the upper bound in (1). For $`u<q-\beta`$ one has $`p\ge\beta/2`$. At $`a=0`$ the surplus there is

```math
                         h(u+\beta)-h(u)-h'(p)\beta .
```

It is strictly positive on the compact limiting range $`0\le u\le p-\beta`$, $`\beta\le p\le p_*`$, by strict concavity. Hence a uniform positive lower bound holds for all sufficiently small positive $`a`$ on the indicated moving range, by continuity and compactness. If the limiting range is empty the case does not arise. This proves (2) with constants fixed independently of $`p`$.

## 2. A sequential coupling in any fixed order

Order the coordinates in any deterministic way and number them accordingly. Given $`X_{<i}`$ let $`M_i`$ be the less probable bit at $`i`$, with a fixed tie rule, and $`U_i=\Pr(X_i=M_i\mid X_{<i})`$. If $`X_i=M_i`$, leave it. Otherwise change it to $`M_i`$ with probability

```math
                         b(U_i)=\frac{v(U_i)-U_i}{1-U_i}.
```

Use fresh independent coins. Thus $`\Pr(Y_i=M_i\mid X_{<i})=v(U_i)`$, and the conditional probability of a change is at most $`\beta`$ given the previous inputs and coins. For $`J=d_H(X,Y)`$ the probability $`\Pr(J>r)`$ is exponentially small. For example the moment generating function is bounded by $`(1-\beta+\beta e^t)^n`$ for $`t>0`$ by conditioning successively.

Conditional on $`J=j`$, the output belongs to $`N_j(S)`$. Since $`H(J)\le\log(n+1)`$, [the tangent bound (3)](PROOF.md#2-two-classical-estimates), with the trivial $`n\log 2`$ entropy bound on the exponentially unlikely tail, gives

```math
                         H(Y)-s\mathbb E J\le n(h(q)-s a)+C d .
```

Define

```math
        e_i=\mathbb E\psi(U_i)+I(Y_i;X_{<i}\mid Y_{<i}).
```

All terms are nonnegative. The conditional law of $`Y_i`$ given $`X_{<i}`$ is unchanged by further conditioning on $`Y_{<i}`$. Since $`\sum_i\mathbb E h(U_i)=n h(p)`$ by the chain rule and $`\mathbb E J=\sum_i\mathbb E(v(U_i)-U_i)`$, we get the exact identity and budget

```math
                  \sum_i e_i=H(Y)-s\mathbb E J-n(h(q)-s a)\le C d.     \qquad\text{(3)}
```

## 3. Recovering the less probable bit from the changed prefix

Let $`\widehat M_i`$ be the less probable value of $`Y_i`$ given $`Y_{<i}`$, with a fixed tie rule. Then

```math
 \begin{aligned}
    \mathbb E (U_i-p)^2+\Pr(M_i\ne\widehat M_i)&\le C e_i,\\
                    \mathbb E D_B(U_i\Vert p)&\le C L e_i .            \qquad\text{(4)}
 \end{aligned}
```

The estimates for $`U_i`$ follow from (1) and (2). For orientation, the conditional probability of $`Y_i=1`$ given $`X_{<i}`$ differs from either $`q`$ or $`1-q`$, according to $`M_i`$, by at most $`|U_i-p|`$. Its squared difference in expectation from the conditional probability given $`Y_{<i}`$ is at most half of the mutual information term in $`e_i`$, by the binary relative entropy inequality. A wrong orientation requires bridging the fixed positive gap from $`q`$ or $`1-q`$ to $`1/2`$. This proves (4).

In particular, conditional on $`Y_{<i}`$ name the bit $`\widehat M_i`$ as one. With $`X_i'=\mathbf1_{\{X_i=\widehat M_i\}}`$ and $`P_i=\Pr(X_i'=1\mid Y_{<i})`$,

```math
      \mathbb E D_B(P_i\Vert p)\le C L e_i,\qquad
      H(X_i\mid Y_{<i})-H(X_i\mid X_{<i})\le C L e_i.                 \qquad\text{(5)}
```

Indeed given both pasts the parameter is $`U_i`$ or $`1-U_i`$. Use (4) when the orientations agree and the bound $`C L`$ otherwise. The expected divergence of this conditional parameter from $`p`$ equals $`\mathbb E D_B(P_i\Vert p)`$ plus $`I(X_i;X_{<i}\mid Y_{<i})`$, which is exactly the displayed entropy difference. $`\square`$
