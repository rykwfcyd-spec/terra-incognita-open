# How much entropy survives in a convolution norm?

<!-- summary:start -->
**In short.** On products of hyperbolic groups and for generating walks on acylindrically hyperbolic groups, the norm of averaging over a typical set of positions recovers the Shannon entropy rate. No length moment is required.

`self-checked` · `proof` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Distance](DISTANCE.md) · [Proof](PROOF.md) · [Two-point extension](ACYLINDRICAL.md)

## The result

Take independent steps of law $`\mu`$ on a countable group $`G`$. Let $`p_n=\mu^{*n}`$ and $`h=\lim H(p_n)/n`$, using natural logarithms. Assume only finite one-step Shannon entropy in the following settings.

- A finite-index subgroup of $`G`$ embeds in a finite direct product of word-hyperbolic groups. Here any such law works.
- $`G`$ is acylindrically hyperbolic and the steps generate it as a semigroup. More generally use the [criterion on projected actions](ACYLINDRICAL.md#1-statement).

There are finite sets $`E_n`$ with $`p_n(E_n)\to1`$ such that convolution on $`\ell^2(G)`$ satisfies

```math
                \|T_{p_n\mathbf1_{E_n}}\|=\exp(-nh/2+o(n)).
```

No restriction of mass bounded away from zero can improve that exponent. No moment of the length, even logarithmic, is required.

## Why discarding small mass matters

The full convolution norm can be large because of exceptionally likely returns. A walk that takes rare giant steps can also end far beyond every exponential radius. A [coding argument](DISTANCE.md) bounds the information needed to specify the **distance**, irrespective of its size. At a coarse grid of times a row of the convolution matrix determines early positions up to subexponentially many choices. A column determines the remaining products at late times. [The dividing time can differ in every coordinate](PROOF.md#4-splitting-a-matrix-one-cut-per-coordinate). This is important for dependent coordinates.

When balls contain infinitely many group elements, [use two times](ACYLINDRICAL.md#3-replacing-the-bounded-balls) to locate each position. A group can have such a useful action and still contain the group of a lamp walk of positive entropy on which the formula fails. The walk must see the action in the second setting.

## Consequences

- [The asymptotic Rényi entropy approaches Shannon entropy from orders above one](ENTROPY.md). The limiting spectral-radius formula for convolution entropy gives the same number. On approach from below an integrability issue remains even in a free group.
- [Every nonsingular stationary action with Koopman representation weakly contained in the regular one has maximal Furstenberg entropy](ENTROPY.md#2-rigidity-for-a-stationary-action).
- [If the return rates of all finite symmetric tests converge](STABILITY.md), entropy cannot jump up at the limit under the stated hypothesis on the **limit** walk. With marked convergence and convergence of the entropies of the steps it is continuous.

## Prior work

[Anderson-Sackaney, de Laat, Samei and Wiersma](https://arxiv.org/abs/2410.19689) and [Yao](https://arxiv.org/abs/2604.15803) give related equalities under rapid decay and moment assumptions. [Chawla, Forghani, Frisch and Tiozzo](https://arxiv.org/abs/2209.02114) remove moments for boundary identification. See [the precise distinctions](ENTROPY.md#3-scope-relative-to-prior-work) and [the comparison for actions](ACYLINDRICAL.md#5-relation-to-boundary-identification). Our proof uses known boundary convergence and gives an estimate on the regular representation. Whether the conclusions hold for every group of rapid decay is open.
