# Exponential separation from diffuse observations in negative curvature

[Edge lamps](LAMPS.md) · [Box inequality](BOX.md)

Let $`X_n`$ be the entire group position of [the lamp walk](LAMPS.md) after $`n`$ steps. Use any sequence of maps $`f_n`$ from its word balls of radius $`n`$ to connected graphs of maximum degree at most $`D`$ with a uniform bound on the thinness of geodesic triangles. Suppose for all pairs

```math
         d(f_n(x),f_n(y))\le L\,d(x,y)+o(n)
```

with $`L`$ fixed and uniform error. Write $`P_n`$ for the law of $`f_n(X_n)`$. For **every** fixed $`a>0`$ there exist $`c,C>0`$ such that for large $`n`$

```math
       P_n\{z:P_n(z)\le e^{-a n}\}\le C e^{-c n}.\qquad\text{(1)}
```

In particular, if $`Q_n`$ has maximum atom at most $`e^{-a n}`$, then $`\|P_n-Q_n\|_{\rm TV}\ge 1-C'e^{-c'n}`$. Split the overlap at $`P_n(z)=e^{-an/2}`$. The same conclusion holds for target laws that satisfy the atom bound after discarding exponentially small mass.

This applies to a simple walk on **any** regular tree of degree at least three, including one run at any fixed positive fraction of the steps chosen independently. Its maximum atom is bounded by the $`n`$-th power of the transition norm, at most $`1-\theta+\theta\,2\sqrt{d-1}/d<1`$ for selection probability $`\theta>0`$. Projecting to one coordinate thus gives exponential separation from the [finite product walks](PROOF.md#2-calculation), irrespective of the number of coordinates, provided it is fixed. In particular replacing the single tree quotient by any such product does not explain the entropy equalities of the lamp walk.

## 1. Discarding exceptional crossing counts

Fix a small number $`\tau>0`$ to be chosen. For each fixed $`\eta>0`$, except for exponentially small probability, the range $`R`$ of the pointer in edges is at most $`\eta n`$ and every crossing count $`N_i`$ is at most $`\tau n`$. The first bound follows from simple walk concentration and a union bound. For the second, crossing an edge over $`\tau n`$ times entails at least $`\tau n/2`$ visits to an endpoint. After a first visit, successive return times to that point are independent copies of a variable $`T`$ of infinite mean. For completeness the first-return decomposition and $`\sum_{k\ge0} \binom{2k}{k}4^{-k} z^{2k}=(1-z^2)^{-1/2}`$ give $`\mathbb E z^T=1-\sqrt{1-z^2}`$. Thus for sufficiently small $`s>0`$ the bound

```math
              e^{sn}(\mathbb E e^{-sT})^{\lfloor\tau n/2\rfloor-1}
```

is exponentially small. Sum over $`O(n)`$ possible sites.

Record the pointer endpoint, interval and the counts on it. With this range restriction there are at most

```math
           (2n+1)^{O(1)}\binom{n+\lfloor\eta n\rfloor}{\lfloor\eta n\rfloor}
                 \ \le\ \exp\{(c_\eta+o(1))n\}
```

possible records, with $`c_\eta\to0`$ as $`\eta\downarrow0`$, by counting weak compositions. Conditional on the record the lamps are independent.

Group the edges successively until a block has total count at least $`\tau n`$, then start the next. Each total is at most $`2\tau n`$ and there are at most $`M=\lceil1/\tau\rceil+1`$ blocks. Pad with empty blocks. Changing one entire block of lamps while keeping the rest fixed changes group position by at most $`(4\tau+2\eta)n`$ in word distance, by [the distance formula](LAMPS.md#2-the-word-distance). The blocks are independent conditional on the record.

## 2. A chain of short steps in one shell

In the target use distance from $`o=f_n(X_0)`$. In a graph with uniformly thin triangles the Gromov product

```math
              (x|y)_o=(d(o,x)+d(o,y)-d(x,y))/2
```

satisfies $`(x|z)_o\ge\min\{(x|y)_o,(y|z)_o\}-C_0`$ with $`C_0`$ uniform. For example points on the two rays at a common radius below $`(x|y)_o`$ by more than the thinness are within twice the thinness, since the opposite side stays at radius at least $`(x|y)_o`$. Apply this twice and the triangle inequality, allowing a constant for rounding to vertices. Consequently a chain of $`M`$ steps each of length at most $`h`$ in a single shell $`r\le d(o,x)\le r+h`$ has endpoints at distance at most $`3h+2C_0 M`$. Only a fixed $`M`$ is needed.

Choose a fixed small $`\gamma>0`$ such that every target ball of radius $`4\gamma n`$ contains at most $`e^{an/3}`$ points for large $`n`$, by bounded degree. Take $`\tau`$ small and then $`\eta`$ small so that $`L(4\tau+2\eta)<\gamma/2`$ and $`c_\eta< a/6`$. Each change of one block gives a step of length at most $`h=\gamma n`$ eventually. There are boundedly many shells of width $`h`$ in the image by the distance assumption.

## 3. The rare points cannot carry much mass

Fix a shell and a record of probability $`w`$. Accept a block tuple if its image lies in that shell and has unconditional atom at most $`e^{-an}`$. Let its conditional acceptance probability be $`\theta`$. Take two independent copies of each block and recombine. By [the box inequality](BOX.md#2-proof-of-1) all $`2^M`$ corners are accepted with conditional probability at least $`\theta^{2^M}`$. In that event the opposite corners have images within distance $`4\gamma n`$ by the preceding chain estimate. They are independent given the record. In any ball of that radius the conditional mass of accepted images is at most $`e^{-2an/3}/w`$ by the atom condition. Hence

```math
                        \theta^{2^M}\le e^{-2an/3}/w.
```

Records of probability below $`e^{-an/3}`$ have exponentially small combined probability by the count in Section 1. On every other record $`\theta`$ is exponentially small, uniformly. Sum over the bounded number of shells and include discarded paths. This proves (1). $`\square`$

This proof gives a fixed exponential threshold. The [information bound](IMAGE.md) is sharper for Shannon entropy and requires a true Lipschitz bound at smaller scales.
