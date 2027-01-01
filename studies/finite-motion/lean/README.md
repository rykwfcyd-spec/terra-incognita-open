# From three delays to every color string

[Statements](Challenge.lean) · [Proofs](GridRecovery.lean) · [Comparison settings](comparator.json)

Let $B_t$ and $K_t$ be strongly continuous self-adjoint semigroups on real inner product spaces. The space of $B$ is finite dimensional. The space of $K$ can be infinite dimensional. For a linear map $J$ and $h>0$, suppose

$$
  \langle Jx,K_t Jy\rangle=\langle x,B_t y\rangle
  \qquad(t=0,h,2h).
$$

At $2h$ it suffices to take $x=y$. Expanding the squared norm of $K_hJx-JB_hx$ gives zero. To halve a delay, take an eigenvector of the target half step with eigenvalue $a$. Both half steps are positive because each is the square of a self-adjoint quarter step. The error on this vector would be an eigenvector of the competing half step with eigenvalue $-a$. Positivity eliminates it for $a>0$, and the squared norm eliminates it for $a=0$. Iterating and taking limits proves $K_tJ=JB_t$ at every nonnegative time (**GridRecovery.recover**).

If $J$ also preserves the constant function and intertwines the color masks, **GridRecovery.words** gives equality of every finite word probability. A list stores the color and the delay to the next reading, with zero after the last reading.

## Where the assumptions come from

Each study constructs $J$ by matching prediction vectors for a spanning list of grid words. The zero-delay Gram matrix preserves all linear relations. Bilinearity extends the other two matrices to the whole span. Single letters sum to the constant function, and the first letter determines how each mask acts.

- [Finite motion](../PROOF.md#2-why-one-spacing-suffices) uses the full space of the finite chain.
- [Forced factors](../../forced-factors/PROOF.md) uses the rank-$r$ prediction space.
- [Forced diffusion](../../forced-diffusion/PROOF.md) uses the 46-dimensional space in Section 4.
- [Toeplitz criterion](../../toeplitz-diffusion-test/PROOF.md) uses the word span $U$, which can have dimension below the ambient bound.

The spanning arguments, the construction of $J$ and the identification of the hidden motion are in the written proofs. Run `lake build` in this directory to check the two theorems and their axiom lists. The independent statements in `Challenge.lean` have proof holes for `lake comparator`.

## Definition checks

[Witnesses.lean](Witnesses.lean) embeds the line along the unit vector (3/5, 4/5). In `proper_embedding` both flows multiply by exp(t). The embedding misses (0, 1), yet all three Gram identities hold at spacing one.

For the two negative examples the plane scales its coordinates by 1 and exp(t). The compressed multiplier is (9 + 16 exp(t))/25. A scalar exponential fitted at time one passes g0 and g1 but fails g2 (`missing_double`). Fitting at time two passes g0 and g2 but fails g1 (`missing_single`). In both cases the plane sends the embedded unit input off the line at time one.
