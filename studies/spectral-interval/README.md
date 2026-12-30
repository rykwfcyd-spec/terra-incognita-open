# A whole interval of return rates at every degree

<!-- summary:start -->
**In short.** At any fixed degree at least three, every spectral radius from that of the tree to one occurs on an infinite Cayley graph. A single ordered family of group quotients varies the return rates of all symmetric walks and the edge Cheeger constants continuously.

`self-checked` · `proof` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Main proof](PROOF.md) · [One common chain](CHAIN.md) · [Information rates](../quotient-entropy/README.md)

## The range

The exponential rate of return of simple random walk on an infinite $`d`$-regular Cayley graph can be **any** number in $`[2\sqrt{d-1}/d,1]`$, at each $`d\ge3`$. This includes [degree three](DEGREE.md) and holds with any prescribed finite girth lower bound. All these examples can be taken residually finite at two, meaning that finite groups of order a power of two distinguish their elements.

More generally start with a finitely generated virtually free group $`\Pi`$, a symmetric step law and a specified quotient $`\Gamma`$. Keep the law fixed. On the quotients of $`\Pi`$ still mapping onto $`\Gamma`$ the spectral radii fill exactly $`[\rho_\Pi,\rho_\Gamma]`$. There is no moment requirement. The [same proof](PROOF.md) applies when a finite-index subgroup embeds in a finite direct product of free groups.

## What else moves continuously?

There is [one ordered family of quotients](CHAIN.md) along which the radii of **every** symmetric law vary continuously at the same time. The same holds for the normalized edge Cheeger constant and for the bottom of the $`p`$-energy for every finite $`p\ge1`$. In particular at fixed degree $`d`$ the Cheeger constants fill $`[0,(d-2)/d]`$. This does not give independent prescription of the parameters.

For the [joint problem with Shannon entropy](JOINT.md), fix any return rate strictly above the tree's. The attainable entropy rates are an interval approaching the tree's entropy from below. The Cheeger constant and the radii of all symmetric walks can stay fixed throughout a nonempty interval. There are only finitely many possible radii at a fixed degree where even approach to the classical sharp lower bound is possible.

## How to move in small steps

Record the crossed edges on a finite graph. Split the list into colors and freely cancel inverse symbols separately in each list. Then give up a little more information at a time.

- [Choose two scales](RECORDS.md). Distinct same-color edges are far apart. The number of colors is fixed before choosing the much larger girth of the graph.
- [Compare return rates](LOCALIZE.md). At the first step cut the trees of reduced lists at random depths. Almost all transitions survive, and paths remaining in each piece stay in a ball that lifts to a tree. Next, forbid reading two particular edges together, including all their translates. A random scalar projection separates the two with high probability while rarely separating neighbors.
- [Iterate](PROOF.md#5-exact-realization-and-finite-separation). Keep all allowed sublists in separate free groups. The intermediate groups remain inside the class for which the argument works. This gives arbitrarily finer **quotients of the preceding group**. Increasing unions of the kernels preserve the limiting return rate exactly.

## What happens on the upper edge of the Cheeger bound

[An explicit subset-sum correction](SHARPNESS.md) restricts approach to equality in the edge Cheeger inequality at fixed degree. Equality fixes every finite energy bottom and every walk operator norm. [The limiting law of heights](DIRECTIONS.md) separates the consequences for a stationary observation from those requiring entropy equality on the full Poisson boundary.

## Prior work

[Tamuz and Zheng, p. 882](https://ems.press/content/serial-article-files/51221#page=4) left closedness of the fixed-walk radius spectrum open. [Kassabov and Pak](https://www.math.ucla.edu/~pak/papers/Nonamenable24.pdf#page=2) studied isolation and cardinality. [A 28 December 2026 preprint contributed by Luca Blanchi](https://hexagonmath.org/2612.10263v1) claims full intervals for all sufficiently large degrees. [Another preprint](https://hexagonmath.org/2612.03720v1) concerns the joint range of speed and the Cheeger constant. The proofs here do not use either result. The binary cover estimate follows [Arzhantseva, Guentner and Špakula](https://www.mat.univie.ac.at/~arjantseva/Abs/CE-not-A.pdf#page=9).

The existence proof uses increasingly large finite groups and does not give an effective presentation for an arbitrary real target.
