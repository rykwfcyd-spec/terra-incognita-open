# Starting as close as desired to the speed of the tree

[Range theorem](PROOF.md) · [Group conventions](WINDOWS.md)

Consider the system $`A_b`$ recording the free product of the individual switches in each interval of $`2b+1`$ sites, for $`b\ge1`$. Include the masks and parities as usual. These are [admissible local records](WINDOWS.md#2-local-records). We show that

```math
                         v(A_b)\longrightarrow (d-2)/d.
```

## 1. Three sites prevent a late change of the initial switch

Couple all systems by the same infinite sequence of uniform letters. Retain just one switch type at the three sites $`-1,0,1`$. The projected word in $`C_2*C_2*C_2`$ is almost surely nonempty after some finite time.

Indeed at successive returns of the pointer to 0, including consecutive visits, its increments are independent of identical law. Returns are finite almost surely by recurrence of the line. The one-cycle law gives positive mass to each of the three generators by the single switch at 0 or by going to a neighbor, switching and coming back. Its convolution operator on square-summable functions has norm strictly less than one. It is a positive mixture of the uniform three-generator walk and a probability operator of norm at most one, with nonzero weight on the former. To see the strict bound for the uniform walk, orient the 3-regular tree toward a fixed end. The operator summing a function over the two children has norm at most $`\sqrt2`$ by Cauchy–Schwarz as each child has one parent. Add its adjoint and divide by three.

Thus the expected number of empty words at the return times is finite. If the word were empty at arbitrarily late times, there would be arbitrarily late times with empty word and pointer at one of the three sites, since changes occur there and the pointer returns to 0. From a neighboring site there is probability $`1/d`$ to go straight to 0 without changing this word. At 0 the desired event already holds. Successive trials at such times, waiting at least two steps to start the next trial, give infinitely many successes on infinite trials almost surely. This follows by bounding the conditional chance of $`k`$ successive failures by $`(1-1/d)^k`$. This contradiction proves the assertion.

No reduced switch word in $`[-b,b]`$, nor the full switch word, can therefore become empty after the **same** random time. Appending one switch to a free product of involutions can change the initial letter only by passing through the empty word. Take $`b`$ large enough for the entire path up to that time to lie in $`[-b,b]`$. The initial switch of the reduced word in that interval then agrees forever with the initial switch of the unrestricted reduced word.

## 2. Reading one edge is enough

In the tree the first letter of the reduced walk is determined by the first surviving switch whenever there is one. If its site is 0, take that switch. Otherwise take the first move toward its site on the line. Indeed the reduced spelling goes by the unique line segments between successive switches, with no neighboring identical switches at the same site, and then to the terminal pointer. This spelling is freely reduced. Thus a decoder using the record of $`[-b,b]`$ alone, with an arbitrary default at identity, gives a letter $`Y_{b,n}`$ at time $`n`$ converging in probability to the limiting first letter $`Y`$ of the tree walk as $`n,b\to\infty`$. The preceding random bounds give agreement for all sufficiently large $`n,b`$ on almost every path.

Let $`S`$ be the first random step and $`X_n`$ the group endpoint in any system. For entropy with natural logarithms,

```math
 I(S;X_n)=H(X_n)-H(X_{n-1})\ \downarrow\ h,
 \qquad h=\lim_n H(X_n)/n.
```

The identity follows by independence and translation, monotonicity by data processing, and the limit by averaging. The tree walk, from its first neighbor, returns to the root with probability $`1/(d-1)`$, by stopping the radial harmonic function $`(d-1)^{-k}`$ at 0 or a distant sphere. On returning its eventual direction is uniform. Thus given $`S`$, the probability that $`Y=S`$ is $`(d-1)/d`$, with probability $`1/(d(d-1))`$ on each other letter. It follows that

```math
                          I(S;Y)=\frac{d-2}{d}\log(d-1).
```

By the finite alphabet convergence and data processing, $`\liminf_b h(A_b)\ge I(S;Y)`$.

Finally $`H(X_n)\le\log(n+1)+\log d+\mathbb E|X_n|\log(d-1)`$ by first giving the radius and then an element on that sphere. Every quotient speed is at most the tree speed $`(d-2)/d`$ by path projection and the tree's radial drift, with only finitely many visits to the root in expectation. These estimates give the claim. $`\square`$
