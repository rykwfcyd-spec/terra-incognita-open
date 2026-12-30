# A counterexample at the exact maximum-atom constraint

[Exact constraint](WAIST.md) · [Without the constraint](PROOF.md)

Write $`m=2^{-n}\binom{n}{\lfloor n/2\rfloor}`$. Among all maps of the cube into a tree containing a binary subtree, with each input edge mapped to an edge or a vertex, the best possible largest atom is $`m`$. Does requiring this **exact** value force the collision probability $`\sum_v p(v)^2`$ to have order $`n^{-1/2}`$, as for the ordinary weight map?

**No.** One can have

```math
                \max_v p(v)=m,\qquad \sum_v p(v)^2\le C n^{-5/8}.          \qquad\text{(1)}
```

The proof uses just two counts and a tree made of a path with one side path at a time. It leaves room between (1) and the unconditional lower bound of order $`1/n`$.

## 1. Two coordinates

Let $`W`$ be the weight, $`k=\lfloor n/2\rfloor`$ and $`y`$ the number of ones in the first $`\lfloor n/2\rfloor`$ bits. Use the two sides $`x=W-k>0`$ and $`x=k-W>0`$ separately, attaching their paths at a common root of mass $`m`$. On either side a bit flip changes each coordinate by at most one. We use the following bounds, uniform in the sign and in integers $`a\ge2`$ and $`h\ge1`$,

```math
 \begin{aligned}
 \Pr(x=a)&\le m-c\min(a^2/n,1)/\sqrt n,
 \\ \Pr(x=a,y=b)&\le C/n,\quad \Pr(x=a\mid y=b)\le C/\sqrt n,
 \\ |\Pr(x=a+h,y\le b)-\Pr(x=a,y\le b)|&\le C h/n .
 \end{aligned}                                                              \qquad\text{(2)}
```

Here $`x`$ in a probability is the signed coordinate for the given side, with no conditioning on the side. The first follows by multiplying ratios of consecutive binomial masses from the center, giving a factor at most $`\exp(-c a(a-1)/n)`$. The others follow by independence of the two half weights and the uniform bounds $`C/\sqrt n`$ for the binomial masses and $`C/n`$ for consecutive differences. For the latter use the ratio formula on the decreasing half, times $`C n^{-1/2}\exp(-c t^2/n)`$ for displacement $`t`$ from the center, then use symmetry. Sum conditionally on $`y`$ for the last inequality.

## 2. Moving the boundary of the unassigned set

First send each layer $`1\le x<a_0=\lceil n^{3/8}\rceil`$ to its own consecutive point of the main path. At the start of a row the unassigned set is $`\{x\ge a\}`$, initially $`a=a_0`$. Choose once for that row

```math
                     h=\lfloor\epsilon\min(a^2/\sqrt n,n^{3/8})\rfloor
```

with $`\epsilon>0`$ a sufficiently small absolute constant. It tends to infinity even in the first row. In this row write $`u`$ for the advancing threshold, initially $`a`$. The unassigned set at each step is

```math
                     A=\{x\ge u+h\,\mathbf1_{\{y\le b\}}\}
```

with a moving division $`b`$, initially $`-\infty`$. Partition the $`y`$-axis in order into $`O(\sqrt n/h)`$ consecutive intervals of probability at most $`C h/\sqrt n`$. This is possible by accumulating mass to $`h/\sqrt n`$ with overshoot $`O(1/\sqrt n)`$ and using a final remainder. Extend the two ends to infinity.

For the next interval $`b<y\le b'`$ take

```math
 \begin{aligned}
 A' &=\{x\ge u+1+h\,\mathbf1_{\{y\le b'\}}\},
 \\ D  &=\{u+1\le x\le u+h-1,\quad b+2\le y\le b'-1\},
 \\ Z  &=A\setminus(A'\cup D).
 \end{aligned}
```

Send $`Z`$ to the next vertex $`v`$ of the main path. Send $`D`$ to the side path attached at $`v`$, at distance

```math
                   \min(x-u,u+h-x,y-b-1,b'-y)
```

from $`v`$, omitting terms with infinite bounds. Then replace $`A,b,u`$ by $`A',b',u+1`$.

Both $`A'`$ and $`D`$ have all neighbors in $`A`$. The two are disjoint with no edges between them, by the one-coordinate margins. A point of $`D`$ adjacent to $`Z`$ has side distance one, and the distance on $`D`$ is nonexpanding. This proves the edge condition by induction, including when a rectangle is empty. At $`b'=+\infty`$ a new row starts with $`a=u+1+h`$ using the value of $`u`$ **before** this last step. End at the first completed row with the next $`a\ge 4\sqrt{n\log n}`$. Map the remaining layers to successive main vertices by $`x`$ alone.

## 3. Paying for each vertex

At each step $`Z`$ is contained in the union of

* the layer $`x=u+h`$ for $`y\le b`$ and $`x=u`$ for $`y>b`$,
* the extra part $`x=u+h`$ over the new interval,
* at most two columns of at most $`h+1`$ consecutive points above $`x=u`$ at the interval ends.

The first piece has mass at most $`\Pr(x=u)+C h/n`$ by (2). The others have mass at most $`C h/n`$ by conditioning on $`y`$ and using the interval bound for the extra layer, and by the joint point bound for the columns. Since $`u\ge a`$, the choice of $`\epsilon`$ ensures that $`Z`$ has mass at most $`m`$ by the first line of (2). Each individual side vertex has mass at most $`C h/n`$ by the same estimates on at most two horizontal and two vertical segments. Thus all side atoms are $`O(n^{-5/8})`$.

The number of main vertices before the far tail is $`O(n^{3/8})`$. Indeed in each range $`B\le a<2B`$ with $`a_0\le B\le n^{7/16}`$ use dyadic $`B`$ starting at $`a_0`$. Row heights are at least $`c B^2/\sqrt n`$, a row increases $`a`$ by at least its height, and each row uses at most $`C n/B^2`$ vertices. Summing

```math
                 C(1+\sqrt n/B)\, n/B^2
```

over these ranges gives $`O(n^{3/8})`$. For larger $`a`$ there are $`O(1+n^{1/8}\sqrt{\log n})`$ rows of at most $`C n^{1/8}`$ vertices each. The remaining layers have total mass $`O(n^{-2})`$ by Hoeffding. Thus the main vertices contribute $`O(n^{3/8}m^2)+O(n^{-2})`$ to the sum of squares. For the sides multiply their maximum mass by their total mass. This proves (1). $`\square`$
