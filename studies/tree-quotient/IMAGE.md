# A sharp square-root bound for reading the entire lamp walk

[Walk](LAMPS.md) · [Product estimate](TENSOR.md) · [Conditioning](BRIDGES.md)

Let $`X_n`$ be the position of the edge-lamp walk on $`\Gamma`$. For every $`K`$-Lipschitz map $`f`$ from its word ball of radius $`n`$ to a graph of maximum degree $`D`$ with $`\delta`$-thin triangles,

```math
                 H_{\rm Sh}(f(X_n))\le C_{K,D,\delta}\sqrt n .\qquad\text{(1)}
```

The class includes every tree of bounded degree. Taking just the lamp at the edge $`[0,1]`$ is a fixed 1-Lipschitz map to $`T_d`$ giving entropy at least $`c_d\sqrt n`$ for large $`n`$. In contrast the starting walk has entropy linear in $`n`$. The upper bound also holds with a factor equal to the number of components for a map to a product of such targets under the sum metric, by projecting and using subadditivity.

## 1. A conditional product representation

Use [the checkpoint record](BRIDGES.md) for the pointer with $`L=\lceil\sqrt n\rceil`$. The record costs $`O(\sqrt n)`$ in entropy. Given it, the line path is a function of $`O(n/L)`$ independent variables, each of which can change at most two neighboring blocks. Include independently, for each possible edge index $`i`$, a tape of $`n`$ independent uniform lamp letters. The entire tape at one index is **one** variable. At the final time its lamp is obtained from the prefix of length $`N_i`$. The joint law is correct since all letters assigned to crossings are independent.

For use in [the image entropy inequality](TENSOR.md#1-a-general-inequality) set

```math
                S=C_K (L+R+M_*),\qquad M_*=\max_i N_i ,
```

where $`R`$ is the pointer range in edges, and take a sufficiently large fixed $`C_K\ge1`$. Write $`Z=f(X_n)`$. All oscillations below are conditional on the record.

* Changing a checkpoint or bridge variable leaves all crossings outside at most $`4L`$ time steps unchanged. Thus $`\sum_i|N_i'-N_i|\le8L`$. With the tapes held fixed, each changed lamp differs in tree distance by at most $`|N_i'-N_i|`$, even if the times of the crossings changed. The two pointer paths cover an interval of length at most $`R+O(L)`$ together. This follows also when changing the final checkpoint, since the start of the affected segment is fixed. The [word formula](LAMPS.md#2-the-word-distance) now bounds the image oscillation by $`O_K(L+R)`$, and $`S`$ changes by at most $`O_K(L)`$.
* A tape change gives no effect when $`N_i=0`$. Otherwise the image oscillation is at most $`K(2N_i+2R)`$ by the same formula. The range and counts stay fixed.

These are bounds on full coordinate slices through the sample. For the first bound, replace the variable in two possible ways. Both resulting ranges are at most $`R+O(L)`$ and the count difference still has the stated bound. Thus $`S`$ bounds all the oscillations of $`Z`$ and is at most $`O_K(n)`$.

## 2. Removing the conditioning

By [the local time estimates](BRIDGES.md#4-local-times), $`\mathbb E S=O_K(\sqrt n)`$. The average of the conditional quantity $`V`$ in the product inequality is at most

```math
         C_K \mathbb E\left[\frac nL(L+R)^2+\sum_i N_i^2+R^3\right]
                                    =O_K(n^{3/2}).
```

The term $`R^3`$ uses that just $`R`$ tapes can affect a given path. The expectation here is over both the checkpoint record and the conditional variables. Apply the product inequality with scale $`H=L`$ for every record and average. This gives $`O_{K,D,\delta}(\sqrt n)`$ conditional entropy. Adding the record cost proves (1).

To see that the order is necessary, take the lamp at $`[0,1]`$. A single generator changes it by at most one. Its conditional entropy given the crossings is at least $`u\log(d-1)`$ times its count, by the outward drift and the uniform sphere lower bound. That count has expectation at least

```math
             \tfrac12\sum_{0\le 2k< n}\Pr(S_{2k}=0)\ge c\sqrt n
```

for the pointer $`S_j`$, by the central binomial coefficient. Conditioning only reduced the entropy. $`\square`$

The low-entropy checkpoint record is important to this order. Giving all lamp counts exactly would produce an elementary bound with an extra logarithm before even estimating the remaining conditional entropy. The [exponential threshold statement](SHADOWS.md) uses a different argument that tolerates larger metric errors.
