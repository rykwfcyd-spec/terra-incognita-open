# The upper half of the Rényi curve misses a dimension

[Proof](PROOF.md) · [Earlier example](../tree-quotient/LAMPS.md)

<!-- summary:start -->
**In short.** Give each edge of a line its own walk on a product of D trees or lines. At each crossing advance the walk on that edge. Every asymptotic Rényi entropy of order at least one agrees with the walk run at a single site. Every positive order below one gives a strict excess.

`self-checked` · `proof` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

Consider the uncertainty of the endpoint of a walk, measured per step. For Rényi order above one, frequent endpoints carry extra weight. For order below one, rare endpoints matter more. Even knowing **every** rate at and above one, including the Shannon rate, can miss a whole family of independent displacements.

Put a regular tree on every edge of the integer line. A pointer takes fair steps on the line. When it crosses an edge, the walk on that tree takes a step. Put another copy of the integer line on each edge, and have the new coordinate take its own independent step at each crossing. The upper half of the curve is unchanged. This remains true however many such coordinates are added.

For $`D`$ simultaneous coordinates per edge, each a line or a regular tree, let $`B`$ be their joint walk run on **one** edge for all time. Then $`\Gamma`$, the walk with the pointer, satisfies

```math
 h_a(\Gamma)=h_a(B) \quad (1\le a\le\infty),\qquad
 h_a(\Gamma)>h_a(B) \quad (0< a<1).
```

At order $`1-\epsilon`$ with $`L=\log(1/\epsilon)`$ the excess is

```math
                   \frac{D^2}{8}\epsilon(L-\log L+O(1))^2.
```

In particular the left derivative at one is infinite in magnitude. The right derivative is finite. The coefficient counts a tree with positive speed and a line with zero speed equally.

## What sets the coefficient?

A small bias $`v`$ of the pointer costs about $`v^2/2`$ per step in relative entropy. It exposes about $`v`$ new edges per step, with about $`1/v`$ visits each. After that many visits each displacement fluctuates on scale $`1/\sqrt v`$. The logarithm of that scale measures the extra information per edge and coordinate. Optimizing the bias gives the lower bound.

Could the unknown crossing counts themselves give another leading term? For the upper bound we describe neighboring **differences** of the observed displacements. The difference of two adjacent counts is controlled by the imbalance between left and right departures from their common site. A martingale estimate works even when the endpoint distribution is deliberately tilted towards rare events. This gives the matching coefficient and the log-log correction. See [Sections 4–6](PROOF.md#4-a-lower-bound-below-one).

## Scope and prior work

[Golubeva, Pan and Tamuz](https://arxiv.org/abs/2307.15827) computed the regular tree rates, obtained a lower bound by biasing a walk on the line for finite lamps, and studied a finite-lamp example. Here a crossing gives exactly one tick to the crossed **edge**, and the dimension dependence uses infinite lamps. The proof only covers the stated updates.
