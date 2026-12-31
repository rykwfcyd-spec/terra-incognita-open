# Six is the first failure of positivity for a reciprocal binary path

[Exact computation](finite_signs.py) · [Reciprocity](RECIPROCITY.md) · [The group problem](HILBERT.md)

## 1. The finite question

Let $`q=3/2`$, $`p=2/5`$, $`u=1/5`$. On a common probability space with initial law $`\nu_0`$ take variables $`s_i\in\{-1,1\}`$ for $`1\le i\le n`$. Put
```math
       K_0=1,\qquad K_i=q^{s_1+\dots+s_i},\qquad \nu_i=K_i\nu_0 .
```
Require all $`\nu_i`$ to be probability measures and require
```math
             D(\nu_i\Vert\nu_j)=D(\nu_j\Vert\nu_i)
                        \quad (0\le i,j\le n).\qquad\text{(1)}
```
Then the matrix of divergences is a matrix of squared Hilbert distances **for every such path through five steps**. At six steps the assertion fails.

The five-step assertion is a computer-assisted result with a finite integer enumeration. The six-step failure has a short rational certificate. This is a question on one path, without assuming that the measures arise as translates of a Poisson boundary law.

## 2. Linear constraints

Write $`d_i=K_i-K_{i-1}`$ and form
```math
                R_{ij}=\mathbb E_0[d_i s_j]/(2u).
```
This is exactly the response of the event $`s_j=1`$ to step $`i`$, divided by $`u`$. It has diagonal one, since under $`\nu_{i-1}`$ the probability that $`s_i=1`$ is $`p`$ and under $`\nu_i`$ it is $`1-p`$.

Condition (1) is equivalent to symmetry of $`R`$. In fact the bilinear pairing of the measure differences with the log-density differences on the edge basis is $`2u\log(q)R`$. The pairing on differences from time zero has entries
```math
  \int(K_i-1)\log K_j\,d\nu_0
       =D(\nu_i\Vert\nu_0)+D(\nu_0\Vert\nu_j)-D(\nu_i\Vert\nu_j).
```
If (1) holds these are symmetric. Conversely if this pairing is symmetric, the skew part of $`D(\nu_i\Vert\nu_j)`$ is a difference of one-index terms. For neighboring indices the divergence in both directions is $`u\log q`$, so successive such terms agree, giving (1) everywhere. In this case a point difference paired with itself gives twice the divergence. The usual polarization of squared distances shows that the required Hilbert realization is equivalent to $`R`$ being positive semidefinite.

For consecutive edges $`i,i+1`$ the symmetry is automatic. With respect to the middle law $`\nu_i`$ the signed measures $`\nu_i-\nu_{i-1}`$ and $`\nu_{i+1}-\nu_i`$ have densities proportional to $`s_i-\nu_i(s_i)`$ and $`s_{i+1}-\nu_i(s_{i+1})`$ with the same factor $`(q-q^{-1})/2`$. Thus only nonconsecutive pairs need be imposed.

## 3. A six-step certificate

Number the sign words by integers with bit $`i-1`$ equal to one for $`s_i=1`$, starting at the **least** significant bit. Give the words
```math
                   7,9,22,25,29,35,38,40,44,50,58
```
the respective masses
```math
                  (8,18,12,18,8,12,18,27,18,9,12)/160 .
```
All others have mass zero. Successive multiplication by $`3/2`$ or $`2/3`$ verifies normalization at all seven times. Substitution gives
```math
  32R=\begin{pmatrix}
  32&-7&-8&3&2&-22
  \\ -7&32&8&-28&-2&12
  \\ -8&8&32&-12&-3&-7
  \\ 3&-28&-12&32&8&-3
  \\ 2&-2&-3&8&32&-12
  \\ -22&12&-7&-3&-12&32
  \end{pmatrix}.
```
In particular it is symmetric. For $`z=(3,-7,2,-6,3,6)^*`$ one has $`z^*Rz=-5/16`$. This directly refutes positivity. All these equalities can also be checked by the first routine called in [the reproduction file](finite_signs.py).


## 4. Why five steps suffice for the positive part

At $`n=5`$ it is enough to take the joint law on the $`32`$ sign words. Use the cone of nonnegative masses, imposing the five homogeneous equations $`\mathbb E_0 d_i=0`$ and the six homogeneous equations for the nonconsecutive pairs in Section 2. Every nonzero ray can be normalized by its sum. The matrix depends linearly on the masses. Thus it suffices to check the extreme rays, up to a common positive scale in the matrix. The cone is pointed and its mass-one slice is a compact polytope.

Here is the enumeration argument, to specify precisely what the code certifies.

1. Initially the rays are the coordinate vectors. Intersect the current cone with one new homogeneous equation. Retain its zero rays. A new extreme ray comes from a two-dimensional face cut across its interior. Indeed the minimal old face containing this ray loses exactly one dimension in that case, and the ray is in the relative interior of the intersection. Conversely every such face gives a new ray.
2. In an orthant intersected with a linear subspace the minimal face containing two rays is specified by their support union. Their sum is positive throughout that union, which proves relative interior there. This face has dimension two exactly when no third old extreme ray is supported in the union. Test this by taking the union of the ray-index sets meeting each column **outside** the support union. The union must contain all but two old rays. A support size exceeding the previous number of equations plus two is impossible for a two-dimensional face by rank-nullity. These two exact tests are implemented with bit sets.
3. For a qualifying pair where the new equation takes opposite values $`a,-b`$, $`a,b>0`$, take $`b`$ times the first ray plus $`a`$ times the second and remove the common integer divisor. Multiplying all density values by $`6^5`$ from the start made the equations integral. The same scaling trick works at six steps.
4. Recheck every equality and all matrix symmetries on each final ray. For the matrix test use a leading diagonal pivot $`c`$. If $`c<0`$, or $`c=0`$ with any nonzero entry in its row, positivity fails. A zero row may be removed. For $`c>0`$ replace the remaining block $`D`$ with $`cD-vv^*`$ where $`v`$ is the rest of the leading column. This is the positively scaled Schur complement. Count each positive pivot toward rank.

Run from this directory with Python 3.10 or newer and no external packages.

    python -B finite_signs.py

The successive ray counts in the given order are $`256,576,2192,656,7076,6788,1668,11282,18860,10501,16666`$. All $`16\,666`$ final matrices are positive semidefinite. The respective numbers of ranks one through five are $`1,15,45,163,16442`$. Shorter paths can be extended by independent signs of positive probability $`p`$. Across the joining time the two directed divergences each add the same single-step divergence, so symmetry persists. This proves the assertion for all shorter lengths too.

## 5. Interpretation

For a walk satisfying the [full two-value condition](CONVERSE.md), restriction of the translated laws to a path obeys these finite constraints by [reciprocity](RECIPROCITY.md). Thus a negative witness using the consecutive edges of a single path at ratio $`3/2`$ would require at least six steps. The six-step data do [extend to a stationary action on a group](EXTENSION.md). That construction does not give the Poisson boundary. The calculation does not settle the existence of a group realizing equality.

Unlike [the matrix example](PATHS.md), which fails the indicator covariance bound, the six-step certificate uses actual common indicators and satisfies divergence symmetry across **every pair** of times.
