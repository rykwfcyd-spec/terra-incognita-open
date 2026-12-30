# Filling an interval over a prescribed quotient

[Interval theorem](RANGE.md) · [Finite extensions](VIRTUAL.md)

## 1. Entropy and spectral radius

In the setting of [the interval theorem](RANGE.md), fix **any** marked quotient $`\Gamma`$ of $`F`$. For each $`h_\Gamma\le t< h_F`$ there is a diagram of marked surjections

```math
                        F\twoheadrightarrow G\twoheadrightarrow\Gamma
```

with $`h_G=t`$ and elementary amenable kernel over $`\Gamma`$. All such $`G`$ have the same spectral radius as $`\Gamma`$ for any symmetric step law pushed down from $`F`$. In fact their convolution operator norms agree for **every** nonnegative summable function pushed down from $`F`$, even without symmetry. Thus at the spectral radius of any proper quotient, all higher entropies short of the free one are available. The measure whose entropy is prescribed is kept fixed.

Here and below the diagonal product of two quotients means the image of the **same** word in both, with the walk using the same increments. The joint entropy need not be the sum. We first give a formula that handles the possible dependence, including information that becomes available only by combining two observations.

## 2. A joint information identity

Let $`G_1,G_2,\ldots`$ be iid steps of finite entropy in any countable group, and let $`Y_n`$ be their product projected to a fixed quotient. Let $`\mathcal T`$ be the tail of the sequence of positions $`Y_n`$. There can also be finitely many register observations $`A^i`$ of the same walk, each a group image. For example a step can first be sent through an automorphism and then through a register system. Write $`A_n^i`$ for the endpoints and $`W_i`$ for the corresponding limiting lamp arrays. Assume for each that

```math
                            H(A^i_n\mid W_i)=o(n)
```

and that a prefix acts on its remaining array by an invertible transformation determined by the register endpoint, as in [the information lemma](BOUNDARY.md#1-the-entropy-is-the-information-in-the-limiting-array). Then

```math
        \lim_n \frac{H(Y_n,(A_n^i)_i)}n
                       = I(G_1;\mathcal T,(W_i)_i).\qquad\text{(1)}
```

The general joining principle for diagonal products appears in [Tamuz and Zheng, Lemma 4.1](https://ems.press/content/serial-article-files/51221#page=14). Here are details that avoid any assumption about a boundary model for the fixed quotient. For $`m\ge n`$, the information in the positions from $`m`$ onward about the first $`n`$ steps is $`H(Y_m)-H(Y_{m-n})`$, by independence of the future and cancellation in the group. For $`n=1`$ this quantity decreases to the entropy rate $`h_Y`$ by data processing and averaging. Taking the decreasing limit for arbitrary fixed $`n`$ gives $`I(G_1,\ldots,G_n;\mathcal T)=n h_Y`$. One can first use a finite partition of the prefix, apply reverse martingale convergence, then bound the loss by the remaining entropy of the prefix. We may work with the raw Borel tail up to null events. Indeed if an event has a representative in every completed future field, the limsup of these representatives belongs to the raw tail and agrees almost surely. The tail and the first $`n`$ steps are conditionally independent given $`Y_n`$. Thus

```math
                     H(Y_n\mid\mathcal T)=H(Y_n)-n h_Y=o(n).
```

Given any fixed initial sequence of steps of positive probability, the tail field on the remaining path is exactly the pullback of the whole tail. Deleting a fixed prefix and translating the later positions by the inverse of its endpoint takes tail events to tail events, as does inserting a fixed prefix and translating the remaining positions. The lamp transformations are likewise invertible. Independence of the remaining steps therefore gives

```math
     I(G_1,\ldots,G_n;\mathcal T,(W_i)_i)
                            = n I(G_1;\mathcal T,(W_i)_i)
```

by the chain rule. The left side is the information of the joint endpoint with these observations since their conditional law uses the prefix only through that endpoint. The remaining conditional entropy of the joint endpoint is at most the sum of the separate conditional entropies, hence $`o(n)`$. This proves (1).

In particular one may approximate the right side from below while retaining $`\mathcal T`$ and observing just a finite list $`D`$ of lamp values. If a second collection of arrays $`(W'_i)_i`$ decodes $`D`$ with arbitrarily small error, then

```math
        I(G_1;\mathcal T,(W'_i)_i)
             \ \ge\ I(G_1;\mathcal T,D)-H(D\mid(W'_i)_i).
```

The error term can be made arbitrarily small since $`D`$ has finite range. This argument imposes no independence between the fixed quotient and the registers.

## 3. Interpolation and the limit

Use the diagonal products of $`\Gamma`$ with the systems of [the interpolation step](OBSERVE.md). At layer zero their entropy rate is $`h_\Gamma`$ by subadditivity of joint entropy and the zero rate of the other factor. The cost of going up one layer is no greater than the conditional endpoint entropy bound already proved there, since conditioning also on the $`\Gamma`$-endpoint can only reduce the cost. At the top layer (1) and the decoding argument just given give entropy at least the **old diagonal entropy** minus any prescribed error. Choose the finite list using (1) before selecting the distance and then the finite image. The full estimates of the interpolation step now hold with this new starting value. All old register relations of bounded pointer diameter are still preserved separately, and in particular the diagonal relations of that diameter persist.

For $`h_\Gamma< t< h_F`$ start with a diagonal product of entropy greater than $`t`$, possible by [the initial systems](BOUNDARY.md#2-initial-systems-close-to-the-free-entropy). Apply [Sections 3–4 of the limit proof](RANGE.md#3-preserving-an-upper-bound-at-a-finite-time) using these diagonal products for the entropy estimates. The register systems themselves still have a limit $`A`$ by persistence of their relations. The limiting diagonal kernel is exactly the intersection of the fixed kernel with the limiting register kernel, by eventual stabilization on each word. So the group obtained at entropy $`t`$ is the diagonal product with $`A`$. Its kernel over $`\Gamma`$ embeds in the elementary amenable group $`A`$ of [Section 5](RANGE.md#5-the-nature-of-the-limiting-group). For $`t=h_\Gamma`$ simply take $`\Gamma`$.

## 4. Why the spectral radius stays fixed

This is the amenable-kernel direction of Kesten's comparison, also used in [Tamuz and Zheng, Section 4, pp. 893–894](https://ems.press/content/serial-article-files/51221#page=16). For clarity consider any surjection $`G\to\Gamma`$ with amenable kernel $`K`$. For a finitely supported nonnegative function on $`G`$, convolution on $`\ell^2(G)`$ has norm at most that on $`\ell^2(\Gamma)`$ after summation over fibers. Indeed replace an input by the function of its $`\ell^2`$ norms on the fibers and use the triangle inequality on each output fiber.

For the reverse inequality take a finitely supported input on the quotient and a section $`s`$ of the quotient map. Lift each value at $`x`$ to that value times a common normalized indicator of a finite Følner set in $`K`$, in coordinates $`s(x)k`$. Left translation by a given $`g`$ from the support changes the kernel coordinate by left multiplication by $`s(\bar g x)^{-1}g s(x)`$. There are only finitely many such elements for the chosen input and convolution. The normalized indicator can be made arbitrarily close in $`\ell^2`$ to all these translates at once, so convolution of the lift approximates the lift of the convolution. Taking the supremum over inputs proves equality. Approximation in $`\ell^1`$ removes finite support. For symmetric probabilities the operators are self-adjoint and this norm is the spectral radius. $`\square`$
