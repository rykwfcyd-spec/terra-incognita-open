# How much can observations tell us about hidden mechanisms?

[Terra Incognita](../../README.md) · [日本語](README.ja.md) · [Detailed guide](guide.md)

All you can see of a box is a lamp that flashes red and blue. Suppose you know the probability of every sequence of colors at every choice of times. Can you tell what moves inside?

**The answer depends on which machines you allow.** Two machines match if they give every color sequence the same probability at the chosen times. Seeing the same sequence once gives no such guarantee.

- In [Foundations](../../studies/foundations/), a machine with a circulating probability current and one in equilibrium look exactly alike through the lamp.
- In [Finite motion](../../studies/finite-motion/), every matching continuous-time equilibrium model with one color per state contains a walk around a pentagon with visits to a private room at each vertex.
- In [Forced diffusion](../../studies/forced-diffusion/), equilibrium requires a hidden angle to undergo Brownian motion on a circle during certain stretches of constant color. Drop equilibrium and jumps among finitely many states reproduce the same color probabilities.

## Read the six studies

The [detailed guide](guide.md) starts with the pentagon and shows how the six arguments fit together.

1. **[Foundations](../../studies/foundations/)** — Why can dissipation vary even among the smallest machines?
2. **[Finite motion](../../studies/finite-motion/)** — How can two colors reveal the structure of a walk with a separate room at each vertex?
3. **[Forced diffusion](../../studies/forced-diffusion/)** — When must a hidden variable move continuously?
4. **[Observation limits](../../studies/observation-limits/)** — How can more readings distinguish two mechanisms that agree at every triple of times?
5. **[Resource tradeoffs](../../studies/resource-tradeoffs/)** — How often must a machine change state, on average, to reproduce the signal?
6. **[All equilibria](../../studies/all-equilibria/)** — If the same predictions occur equally often, must the transitions between them also agree?

## Relation to earlier work

Partial identification and control theory both ask which properties hold across all systems compatible with the data. For machines that give the same color probabilities, these studies calculate how far dissipation can vary and give conditions under which every machine contains the same motion. [Comparison and references](../../studies/foundations/PROOF.md#7-relation-to-prior-work-and-terminology)

## An open question

How low can dissipation fall when we specify two probabilities from three readings? The sixth study gives the exact discrete-time minimum. When that minimum is positive and finite, finite-state continuous-time models obey a strictly higher lower bound. What is the exact continuous-time infimum? [Proof and scope](../../studies/all-equilibria/PROOF.md#9-scope-and-open-cases)
