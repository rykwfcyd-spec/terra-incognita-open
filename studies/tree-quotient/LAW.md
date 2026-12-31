# One distribution seen from every direction

[The kernel of limiting differences](SYNCHRONY.md) · [Symmetry of relative entropy without the extra hypothesis](RECIPROCITY.md)

## 1. A fluctuation identity

Assume the hypotheses of [eventual agreement](SYNCHRONY.md#1-from-eventual-agreement-to-compactness), including finite support, symmetry and the two likelihood ratios $`q,1/q`$ on the full Poisson boundary. Write $`H_g(\xi)=\xi(g)`$, $`K_g=q^{H_g}`$ and $`p=1/(q+1)`$. Use the continuous map $`\xi\mapsto B_\xi`$ into $`L^2(\nu)`$ constructed there.

**Theorem.** The law of $`B_\xi(z)`$ for $`z\sim\nu`$ is the same for every $`\xi\in X`$. It is supported on a translate of $`2\mathbb Z`$, has mean zero and has an exponential moment. Furthermore at every group element $`g`$ and integer $`j`$,
```math
                      \Pr_\nu(H_g=-j)=q^j\Pr_\nu(H_g=j).\qquad\text{(1)}
```
Thus the whole distribution, and not just its first moment, has a reversal rule. The initial hypothesis compares directions along a random path. Formula (1) holds for arbitrary fixed words.

## 2. Changing the starting point

For every $`g`$ and every fixed $`\xi`$ we have in $`L^2(d\nu(z))`$
```math
                 B_\xi(gz)= B_{g^{-1}\xi}(z)+H_g(\xi)-H_{g^{-1}}(z).\qquad\text{(2)}
```
In fact, subtract the statements for $`\xi,\eta`$. A path prefixed by a word ending at $`g`$ has the limiting height difference for $`g^{-1}\xi,g^{-1}\eta`$ shifted by $`H_g(\xi)-H_g(\eta)`$. This gives the difference identity for all fixed pairs, by conditioning on a positive probability prefix. The transformation by $`g`$ is bounded on $`L^2`$ for this fixed word. Integrate over $`\eta\sim\nu`$. The average of $`B_\eta(gz)`$ is zero and that of $`B_{g^{-1}\eta}(z)`$ is $`H_{g^{-1}}(z)-\int H_{g^{-1}}\,d\nu`$ by [the symmetric kernel identity](SYNCHRONY.md#3-a-symmetric-kernel-from-limiting-differences). The mean heights at $`g,g^{-1}`$ agree by [reciprocity](RECIPROCITY.md). This proves (2).

The differences $`B_\xi-B_\eta`$ are even integer valued with a uniform exponential tail, by the bound by twice the number of disagreements. Jensen's inequality in $`\eta`$ gives a uniform exponential moment of $`|B_\xi|`$. For small real $`t`$, put
```math
                    M_t(\xi)=\int q^{tB_\xi(z)}\,d\nu(z).
```
This is continuous by the norm continuity and uniform integrability. Changing variables in (2) gives
```math
       \int q^{tB_\xi(z)} K_g(z)^{1-t}\,d\nu(z)
                       =K_g(\xi)^t M_t(g^{-1}\xi).\qquad\text{(3)}
```
Average over a step $`g=s`$ of law $`\mu`$. For every $`\xi`$ we have
```math
      \sum_s \mu(s)K_s(\xi)^t=a_t=pq^t+(1-p)q^{-t}=a_{1-t}.
```
Therefore $`M_t`$ is harmonic for the transition $`\xi\mapsto s^{-1}\xi`$ with probabilities $`\mu(s)K_s(\xi)^t/a_t`$. Every supported move has positive weight. The closed set of maxima is invariant, so by minimality it is the whole compact space. The common moment generating function near zero determines the law.

For the lattice assertion, compare every row to a fixed row modulo $`2`$. The residue of $`B_\xi(z)`$ can only depend on $`z`$ almost everywhere. By symmetry it can also only depend on $`\xi`$, so it is constant for the product measure. The common row law proves the assertion for every $`\xi`$.

Finally integrate (3) in $`\xi`$. Symmetry and the common row law cancel the factor $`M_t`$ and give
```math
                           \int K_g^{1-t}\,d\nu=\int K_g^t\,d\nu.
```
Both sides are Laurent polynomials in $`q^t`$. Equality on an interval proves (1). $`\square`$

## 3. The distribution at a specified step

Write the common probabilities as $`P_n`$ at $`c+2n`$, $`n\in\mathbb Z`$. For a step $`s`$ write $`A=\{H_s=1\}`$. The probabilities
```math
                 \Pr_\nu\{z\in A,\ B_\xi(z)=c+2n\}
```
depend only on $`n`$ and on whether $`\xi\in A`$. In the two cases they are respectively
```math
           A_n=(q-1)\sum_{j\ge1}q^{-2j} P_{n-j},
              \qquad D_n=(P_n-A_n)/q.\qquad\text{(4)}
```
Indeed for fixed $`\xi\in A`$ write $`A_n(\xi)`$ for these probabilities. Under $`z\sim\nu_s`$ the variable $`B_\xi(z)-H_s(\xi)-H_s(z)`$ has the common law by (2). Hence
```math
                 P_n=q A_{n+1}(\xi)+q^{-1}(P_n-A_n(\xi)).
```
Iteration backwards proves the first formula since the probabilities are bounded. For $`\xi\notin A`$ the corresponding recursion is
```math
                 P_n=qD_n(\xi)+q^{-1}(P_{n-1}-D_{n-1}(\xi)).
```
It too has a unique bounded solution and substitution gives the second formula.

In particular $`q^{n}A_n`$ is nondecreasing, since
```math
                 q A_{n+1}-A_n=(1-1/q)(P_n-A_n)\ge0.
```
Some $`A_n`$ is positive since their sum is $`p`$. Consequently the common law has atoms at **every sufficiently large lattice point** with $`P_n\ge C q^{-n}`$ there for some $`C>0`$. Its exponential moment at $`t=1/2`$ diverges. If it has a lowest level, then at that level the two directions cannot both be high on the same step. This follows from $`A_n=0`$ there.

## 4. Relation to boundary operators

For small real $`t`$ the symmetric kernel $`q^{tB_\xi(z)}/M_t`$ defines a compact self-adjoint Markov operator $`T_t`$ since it is square integrable. With $`\pi_t(g)f=K_g^t(f\circ g^{-1})`$, the same change of variables gives
```math
                T_t\pi_{1-t}(g)=\pi_t(g)T_t .
```
Equation (3) applied to a step, with both powers written as affine functions of its high indicator, gives the eigenvalue
```math
           \frac{q^t-q^{-t}}{q^{1-t}-q^{t-1}}
```
on every centered step indicator.

For comparison, [Boyer and Picaud, §§1.4–1.5](https://arxiv.org/pdf/2201.00077#page=3) study exponential kernels built from the boundary Gromov product for hyperbolic groups, their row normalizations and a related intertwining identity. See also [Boucher](https://arxiv.org/abs/2007.15369) for conditionally negative metrics in negative curvature. On a regular tree the kernel $`B`$ here is twice the common initial path length of the two ends, centered by its expectation. On finite products it adds over the factors, by the limiting height differences. Here the row normalization is proved constant using the exact two step values and minimality, without a curvature assumption. A Markov kernel taking positive values need not be positive semidefinite as a quadratic form. The [Hilbert criterion](HILBERT.md) requires a positive semidefinite form.
