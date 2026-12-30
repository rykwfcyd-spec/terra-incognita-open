# Entropy of images of independent variables

[The edge-lamp estimate](IMAGE.md)

## 1. A general inequality

Let $`X`$ have independent coordinates, $`Z=f(X)`$ take values in a connected graph of maximum degree $`D`$ with geodesic triangles $`\delta`$-thin, and $`S=S(X)`$ take values in $`[1,M]`$. For simplicity use finite supports. Write $`\mathrm{osc}_i`$ for the diameter when varying just coordinate $`i`$ with the others fixed. Suppose

```math
          \mathrm{osc}_i f\le S(X)\quad\text{for every }i.
```

In particular, this holds if $`S`$ bounds the largest distance from any two images in a coordinate slice through the given input. Put

```math
        V=\sum_i\mathbb E\left[(\mathrm{osc}_i f)^2+
                                        (\mathrm{osc}_i S)^2\right].
```

For any $`H\ge1`$,

```math
         H_{\rm Sh}(Z)\le C_{D,\delta}
             \left(H+\mathbb E S+\frac V{H^2}+\log(2M)\right).\qquad\text{(1)}
```

In the case of deterministic coordinate bounds $`c_i`$ take $`S=\max(1,\max_i c_i)`$ and $`H=\max(1,(\sum_i c_i^2)^{1/3})`$. This bounds the entropy by a constant times

```math
                         1+\max_i c_i+(\textstyle\sum_i c_i^2)^{1/3}.
```

The bound does not depend on the alphabet sizes or smallest input probabilities.

## 2. A partition at one scale

At each integer scale $`h\ge1`$ partition the target into sets of diameter at most $`C_\delta h`$. They can be colored with $`C_{D,\delta}`$ colors so that distinct sets of one color are separated by more than $`5h`$.

Here are details. Fix a root and a chosen geodesic to every vertex. In a shell of radii $`jh`$ to $`(j+1)h`$ excluding the upper endpoint, group vertices by their geodesic point at integer depth

```math
            \max(0,jh-3h-\lceil\delta\rceil-2).
```

Two points in the same group have the asserted distance bound by going through this point. If two vertices in the shell are at distance at most $`5h`$, their Gromov product at the root is at least $`jh-5h/2`$. Except for the trivial grouping at depth zero, the chosen depth is below this by more than $`\delta`$. By thinness the two chosen geodesic points there are within $`2\delta+2`$ of one another. Indeed every point of the opposite side is at distance at least that Gromov product from the root. Color the possible geodesic points so close but distinct ones have different colors, by greedy coloring of a fixed graph power of bounded degree. Add the residue of $`j`$ modulo eight to the color. This proves the partition assertion.

## 3. Entropy on the coordinate slices

For $`T\ge0`$ put $`\mathrm{Ent}(T)=\mathbb E(T\log T)-\mathbb ET\log\mathbb ET`$, with $`0\log0=0`$. The standard tensorization inequality gives

```math
                      \mathrm{Ent}(T)
                          \le\sum_i\mathbb E\mathrm{Ent}_i(T).
```

One proof normalizes $`T`$ to a probability density relative to the product law. In the chain rule for its relative entropy, conditioning on all other coordinates in place of the preceding ones increases each conditional term by convexity. Multiplying back by $`\mathbb ET`$ proves the claim. This is the usual [entropy method](https://swh.princeton.edu/~rvan/migrated-to-math-2018-06-20/APC550.pdf#page=65).

For $`g\ge0`$,

```math
             \mathrm{Ent}_i(g^2)\le
             \frac{\mathrm{Var}_i(g^2)}{\mathbb E_i g^2}
                        \le 2(\mathrm{osc}_i g)^2 .
```

The first bound follows from $`\log t\le t-1`$, the second from two independent copies and $`(g+g')^2\le2(g^2+(g')^2)`$. Use zero when the denominator vanishes.

Use scales $`h=2^j\lceil H\rceil`$ for $`j=0,1,\ldots`$ through the first one at least $`M`$. Assign the sample to the least of these scales at least $`S`$ and the set $`A`$ of that partition containing $`Z`$. Denote the resulting probabilities by $`p_{h,A}`$ and use the functions

```math
     g_{h,A}=\min(1,(2-S/h)_+)\,(1-\mathrm{dist}(Z,A)/h)_+ .
```

They are one on their assigned samples. Put $`w_{h,A}=\mathbb E g_{h,A}^2`$. On a fixed coordinate slice at most one set of any color has a function positive anywhere on the slice. Indeed at such an input $`S<2h`$, so the entire slice has image diameter at most $`2h`$. Two such sets would be within $`4h`$ of one another. For each occurring function the oscillation is at most $`(\mathrm{osc}_i f+\mathrm{osc}_i S)/h`$. Therefore

```math
             \sum_A\mathrm{Ent}(g_{h,A}^2)\le C V/h^2.
```

Importantly, the sum over the sets was taken **within** each coordinate slice. A separate estimate of the worst possible oscillation for every set would pay for far too many outputs.

## 4. Counting the information

At each input at most a bounded number of the functions at a given scale are positive. Thus $`\sum_A w_{h,A}\le C`$ and

```math
 \sum_A p_{h,A}\log(1/w_{h,A})
        \le \sum_A\mathrm{Ent}(g_{h,A}^2)+C
```

by $`-t\log t\le1/e`$ on $`[0,1]`$. Omit zero terms. Sum over scales and compare $`p`$ to $`w`$ normalized by its total, using nonnegative relative entropy. This bounds the entropy of the scale and set together by $`C(V/H^2+\log(2M))`$. Given them, at most $`O_{D,\delta}(h)`$ further nats are needed for the point by the diameter and degree bounds. The assigned scale is at most $`2(S+\lceil H\rceil)`$. This proves (1). $`\square`$
