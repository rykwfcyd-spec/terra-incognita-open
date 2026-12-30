# One recurrent pointer for all the conjugates

[Finite-index theorem](VIRTUAL.md) · [Simultaneous registers](FAMILY.md)

Let $`\Pi`$ be a finitely generated virtually free group, i.e. it contains a free subgroup of finite index. Suppose $`H\le\Pi`$ is not virtually cyclic. Applications take $`H`$ generated **as a group** by the support of a step law. It need not be finitely generated.

## 1. Making room in a finite cover

We construct a finite-index normal free subgroup $`M`$ of $`\Pi`$ and a homomorphism

```math
                      p:M\longrightarrow D=\mathbb Z\rtimes\{1,-1\}
```

with the following properties for every $`g\in\Pi`$, writing $`H_g=g(H\cap M)g^{-1}`$.

- The image $`p(H_g)`$ contains both a reflection and a nonzero translation, so has finite index in $`D`$.
- The kernel of $`p`$ on $`H_g`$ contains a word with nonzero class in the abelianization of $`M`$ modulo two.

Start with a free subgroup $`B`$ of finite index. Since $`H\cap B`$ has finite index in $`H`$ and is free, it contains a finitely generated free subgroup $`J`$ of rank at least two. By [Marshall Hall's theorem, e.g. Kapovich and Myasnikov, Theorem 8.11](https://arxiv.org/pdf/math/0202285#page=23), $`J`$ is a free factor in a finite-index subgroup of $`B`$. To see the part used here, take in the covering of a basis bouquet for $`J\le B`$ the finite connected union of the based loops spelling chosen generators of $`J`$. Its fundamental group maps injectively with image $`J`$. For each generator, match up missing incoming and outgoing edges of that label on these same vertices. This completes a finite covering, and the connected subgraph gives a free factor by taking a spanning tree.

Let $`M_0`$ be the normal core in $`\Pi`$ of this last covering subgroup. Then $`J_0=J\cap M_0`$ is a free factor of $`M_0`$. Indeed whenever $`A`$ is a free factor of a free group $`L`$ and $`B'\le L`$, the based component of the lift of the subbouquet for $`A`$ to the covering for $`B'`$ realizes $`A\cap B'`$ and is a connected subgraph, hence yields a free factor. Write $`r=\mathrm{rank}(M_0)`$ and $`s=\mathrm{rank}(J_0)\ge2`$.

Take $`M`$ to be the kernel of abelianization modulo a large integer $`k`$ in $`M_0`$. It is characteristic there, hence normal in $`\Pi`$. We have

```math
 [\Pi:M]=[\Pi:M_0]k^r,\qquad
        \mathrm{rank}(J\cap M)=1+(s-1)k^s .
```

The latter follows because $`J_0`$ is a free factor, so the index in $`J_0`$ is $`k^s`$, and by counting edges and vertices in the associated cover of a bouquet. Each conjugate $`L_g=g(J\cap M)g^{-1}`$ is a free factor of $`M`$ contained in $`H_g`$.

Choose a homomorphism $`\chi:M\to\{1,-1\}`$ uniformly from all such characters. Its restriction to each $`L_g`$ is uniform by the free factor property. It suffices to impose nontriviality once per coset modulo $`M`$, because characters are invariant under inner conjugacy. The probability of a failure is at most

```math
                     [\Pi:M_0] k^r\, 2^{-1-(s-1)k^s},
```

less than one for large $`k`$. Fix a successful character and take $`k`$ large enough also for the displayed rank of $`L_g`$ to be at least three.

## 2. The integer coordinates and a parity witness

On a fixed free basis of $`M`$, assign the signs from $`\chi`$ and arbitrary integer coordinates to define $`p`$. For each of the finitely many representatives $`g`$, take a basis of $`L_g`$ with one negative sign and all other signs positive. This can be done by multiplying the other negative generators by the first negative one. Designate two positive basis elements $`b,c`$ there. The integer coordinate of $`p(b)`$ is an integer linear form in the coordinates assigned on the basis of $`M`$. It is not identically zero. Indeed a homomorphism with the prescribed signs can be assigned freely on an extended basis containing this basis of $`L_g`$. In particular it can send $`b`$ to translation by one. Avoid the finitely many zero hyperplanes simultaneously by choosing integer coordinates, for instance successive powers of an integer outside a finite set.

Now $`p(b)`$ is a nonzero translation and the negative generator gives a reflection. Write $`p(b),p(c)`$ as translations by $`B,C`$. Choose a primitive integer pair $`(m,n)`$ with $`mB+nC=0`$. Then $`b^m c^n`$ belongs to the kernel and has nonzero abelianization modulo two in $`M`$, since at least one exponent is odd and the two basis elements extend to a basis of $`M`$. Both properties in Section 1 persist under conjugation by $`M`$. This proves the construction.

## 3. Directed loops suffice

Here is an elementary fact used twice. Let $`T`$ generate a group $`L`$ as a group, and let $`q:L\to\Delta`$ be a surjection for which $`q(T)`$ generates $`\Delta`$ as a **semigroup**. Then $`\ker q`$ is generated as a group by words in $`T`$ alone whose image is identity. Empty words are allowed.

For each $`z\in\Delta`$ take words $`u_z,v_z`$ in $`T`$ mapping to $`z`$ and $`z^{-1}`$ respectively, with empty choices at identity. For an edge $`z\to z'=zq(a)`$, $`a\in T`$, its based word factors as

```math
            u_z a u_{z'}^{-1}=(u_z a v_{z'})(u_{z'}v_{z'})^{-1}.
```

Both parenthesized words are positive loops. For a reverse edge take the inverse of this expression. Multiplying along any closed path from identity telescopes to the original word. This proves the fact without assuming that inverse steps have positive probability.

It applies to any finite image. It applies also to $`p`$ on $`H_g`$. Indeed in an infinite dihedral image containing reflections, at least one member of a generating set must be a reflection. All reflections are their own inverses, and a translation's inverse is obtained by conjugating it by that reflection. Consequently any set $`T`$ generating $`H_g`$ as a group includes, among its **positive words**, a loop for $`p`$ with nonzero abelianization modulo two in $`M`$. Otherwise the entire kernel would have zero such image by the fact just proved, contradicting Section 2.

In a basis of $`M`$, each such loop has some directed port with odd signed traversal count. For each basis letter the sum of its signed counters over the ports is its exponent sum. This is the input used in [the common address construction](FAMILY.md).
