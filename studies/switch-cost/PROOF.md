# Exact laws at a fixed bin width

[Target and conventions](../switch-resolution/DIFFUSION.md) · [Observable space](../forced-diffusion/PROOF.md) · [Finite construction](BIN-FINITE.md)

## Lower bound

Use the [residual test, Sections 5–6](BIN-RESIDUAL.md) with its tolerance constant set to one. Its conclusion is a same-color jump rate of at least c N⁴. Let N be the ceiling of D A^(1/4) for fixed D with c D⁴ > 1. Combine adjacent bins into width h = b ceil(N^(−2)/b). For large A, h lies between N^(−2) and the test ceiling because h=b for b ≥ N^(−2) and otherwise h ≤ 2N^(−2). Take a window h floor(1/h). The exact law supplies every score used in this window.

If the [square-root flow defect](FLOW-DEFECT.md) were at most N^(−11)/h, all hypotheses would hold and the activity budget would be exceeded. For general state spaces fix the parameters first and use [finite partitions](../switch-resolution/PATH-PARTITIONS.md) to make the errors of all the bounded scores smaller than N^(−11). Neither activity nor defect increases. Dissipation is at least twice the defect. Since h ≤ 2 max(b,N^(−2)), the claimed lower bound follows.

The residual test uses only the estimates in [Section 1](DIRECTED-PRECISION.md). Its fixed operators follow from residual equations (2), (3), (6). For [localization, Section 3](DIRECTED-SITES.md), equation (4) and the bound on B by a constant times √h times the tolerance scale give the weak residual without the square-root precision term. This supplies (4), (5) there and the diverging angular scale for the five steps in the directed estimate. In the angular proofs a capitalized short name such as [SHARP](ROOTS-DIFFUSION-SHARP.md) denotes the file with prefix ROOTS-DIFFUSION-.

## Upper bound and attainment

Take the largest index on the [geometric sequence](ROOTS-DIFFUSION-SHORT.md) with C/p ≤ A, using a common cost constant. Write N=p^(−1/4). Then N is comparable to A^(1/4). For bounded b N² the all-time cost N^(−9) is within a factor max(1,b N²) of the smaller cost. Above the fixed crossover threshold the [finite resonance construction](BIN-FINITE-PULSE.md) costs at most a constant times N^(−11)/b. Choose the auxiliary precision after fixing N and b. The [stationary normalization](BIN-FINITE-ENERGY.md) preserves the law for arbitrarily many bins.

At fixed A and b take a minimizing sequence with bounded dissipation. Approximate its i-th member up to time i within 1/i in path variation by finite partitions. Each fixed finite count law converges to the target. [Compactness](ACTIVITY-COMPACTNESS.md) and [the marked limit](BIN-LIMIT.md) then have target component of mass one. The short-interval bound rules out merged switches. The limiting pure jump model obeys both budgets and attains the infimum on a standard Borel space.

[Skinner–Dunkel, equation (2)](https://math.mit.edu/~dunkel/Papers/2021SkDu_PRL.pdf) uses the stationary dissipation formula. [Aznagulov, Theorems A and B](https://arxiv.org/pdf/2609.14623v2#page=4) treats a different cost. [Peralta, Proposition 8 and Theorem 9](https://arxiv.org/pdf/2603.28047v1#page=8) uses densities at zero gaps, which the binned law does not specify.
