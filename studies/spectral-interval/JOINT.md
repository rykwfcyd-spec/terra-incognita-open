# What can vary at a fixed return rate?

[Common chain](CHAIN.md) · [Relative entropy construction](../quotient-entropy/VIRTUAL.md)

## 1. Vertical sections and a common rectangle

Use the simple walk on an infinite $`d`$-regular Cayley graph with $`d\ge3`$. Set

```math
 r_d=\frac{2\sqrt{d-1}}d,\qquad
 v_d=\frac{d-2}d,\qquad h_d=v_d\log(d-1).
```

Write $`r`$ for the spectral radius, $`c`$ for the normalized edge Cheeger constant, $`h`$ for the asymptotic Shannon entropy and $`\ell`$ for the speed in word distance. We may require any fixed finite lower bound on the girth.

**Proposition.** For any $`r_*\in(r_d,1]`$ there is $`h_*< h_d`$ such that **every** pair

```math
                           r_*\le r\le1,\qquad h_*\le h< h_d\qquad\text{(1)}
```

is attained. The examples can all be taken with $`d`$ distinct involutory generators. At each fixed $`r`$ in (1) the construction keeps $`c`$, all the finite-exponent energy bottoms and the return rates of **all** symmetric laws on the marked generators and their words unchanged while varying $`h`$ over that interval. At $`r=1`$ the entire $`[0,h_d)`$ occurs.

Indeed take the [common chain at fixed degree](CHAIN.md#5-at-fixed-degree), writing $`Q_r`$ for the groups between the tree group $`\Pi=*_{i=1}^d C_2`$ and a virtually cyclic group with the required local ball. The number $`h_*=h_{Q_{r_*}}`$ is strictly below $`h_d`$ by the [strict loss on any nontree](../quotient-entropy/DEGREE.md#upper-bound-and-its-equality-case). For $`r\ge r_*`$, $`Q_r`$ is a quotient of $`Q_{r_*}`$, hence $`h_{Q_r}\le h_*`$. Use [the relative theorem](../quotient-entropy/VIRTUAL.md#1-statement) with fixed factor $`Q_r`$ and target $`h`$. The resulting quotient of $`\Pi`$ maps onto $`Q_r`$ with amenable kernel, so [the comparison for all energies](CHAIN.md#2-monotonicity-equalities-and-small-changes) proves the simultaneous assertions. It retains the local ball and infinitude. At the virtually cyclic endpoint $`h_{Q_1}=0`$.

More generally whenever **one** Cayley graph of degree $`d`$ has $`(r,c,h_0)`$ with $`h_0< h_d`$, the same $`(r,c)`$ occurs with every $`h\in[h_0,h_d)`$. Use the tree cover group with the original involutions and inverse pairs, as in [the degree argument](../quotient-entropy/DEGREE.md). Thus for each fixed $`r>r_d`$ the entire vertical section is an interval open at the top and with supremum $`h_d`$. Its infimum need not be identified to deduce this. At $`r_d`$ the entropy lower bound below gives $`h=h_d`$.

At each fixed $`r>r_d`$ one also has $`\sup\ell=v_d`$. Indeed the sphere of radius $`k`$ has at most $`d(d-1)^{k-1}`$ vertices for $`k\ge1`$. Coding the length first gives $`h\le\ell\log(d-1)`$. The tree projects to the walk and has speed $`v_d`$, proving the other bound.

## 2. A restriction at the bottom

[Gouëzel, Mathéus and Maucourant, Theorem 1.2](https://ems.press/content/serial-article-files/29744#page=3) give

```math
                     h\ge F(r)=2\sqrt{1-r^2}\mathrm{atanh}\,\sqrt{1-r^2}.
```

For a fixed $`d`$, even approach to equality requires

```math
              r\ \longrightarrow\ \text{the finite set }\;
      \mathcal R_d=\left\{\frac{2\sqrt{k(d-k)}}d:1\le k< d/2\right\}
                                     \cup\{1\}.\qquad\text{(2)}
```

In particular the drop of $`h`$ from its tree value tends uniformly to zero as $`r\downarrow r_d`$. The speed then tends to $`v_d`$ as well.

For (2) consider the distribution on $`d`$-tuples of the likelihood ratios $`K_s`$ of generator translates of the Poisson boundary measure with respect to that measure. Each entry belongs to $`[1/d,d]`$ by stationarity, the inverse cocycle rule and symmetry. The entries sum to $`d`$ almost surely. Take any sequence with $`h-F(r)\to0`$, and pass to a limit of $`r`$ and a weak limit of the tuple laws on this compact set. In the [two nonnegative terms of the Jensen proof](../tree-quotient/CONVERSE.md#3-a-two-sided-estimate-before-equality) all functions of the tuple are continuous. Both terms must vanish at the limit, so each entry is either $`q`$ or $`1/q`$ for the same $`q\ge1`$ with $`r=2\sqrt q/(q+1)`$ at the limit. If $`q>1`$, counting $`k`$ high entries gives $`k/d=1/(1+q)`$. This is (2). Consequently every closed set of radii disjoint from $`\mathcal R_d`$ has a positive uniform gap at this degree.

Whenever $`q=(d-k)/k`$ is an integer, the candidate lower endpoint really occurs. Use a product of $`k`$ trees of degree $`q+1`$ with the [asynchronous simple walk](../tree-quotient/PROOF.md#2-calculation). If a girth bound is required, take its diagonal with a finite quotient of $`\Pi`$ preserving the desired ball. This extension has finite kernel, which changes the endpoint entropy by at most the log kernel size and preserves all return rates. At $`1`$ use the virtually cyclic group. The argument for these cases establishes the entire vertical section, including its lower endpoint. At nonintegral ratios [the hyperbolic obstruction](../tree-quotient/ARITHMETIC.md) and [the Hilbert space criterion](../tree-quotient/HILBERT.md) rule out equality in two classes.
