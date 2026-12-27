# The least energy behind a record, computed without choosing the number of hidden states

<!-- summary:start -->
**In short.** How much energy must be wasted to produce a given record, if the hidden machine may have any number of states? This study turns the question into one linear optimisation problem that depends only on the record. It also shows that hidden decay rates which cancel in the record can all be replaced by a single one chosen in advance, at almost no extra cost.

`self-checked` · `proof` · `computation` · `no match found` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Setting

A machine is a stationary, irreducible Markov chain in continuous time with finitely many hidden states, each showing letter A or B. No state changes its name under time reversal. Its dissipation is the entropy production rate: the sum over pairs of states of (F − F′)·log(F/F′), with F and F′ the stationary flows in the two directions and natural logarithms. Here the number of letters may be any finite number. A record is the full stationary law of the letters over time. Let V be the infimum of the dissipation over all finite machines that produce the record exactly.

For a fixed number of states this is a minimisation with polynomial constraints. The difficulty is that more states may always help.

## An exact dual

A hidden state matters only through the predictions it makes about the future letters. Describe it by the list f of these predictions, and let p be the list for the record itself. D is the shift of a list by one letter, which can be read off from f.

**Theorem 1.** V is the infimum of one linear programme whose unknowns are the times spent at such points f and the flows between them, with finitely many of them positive. A countable set of points and links, determined by the record, is enough. Moreover

    V = max γ(p),

over linear functionals γ and ψ_f and numbers φ_f that satisfy, at each usable point and link,

    γ(f) ≤ ψ_f(Df),
    t·u_fg + u_gf ≤ (t − 1)·log t   for all t > 0,     where u_fg = φ_g − φ_f + ψ_f(g − f).

The maximum is reached even if no finite machine reaches V. The number of states does not appear.

## One extra decay rate is enough

Let the stays be independent, with A exponential, and let λ be the slowest decay rate of B. A machine may contain decay rates that cancel in the record, and [they can lower the cost](../no-cheapest-machine/).

**Theorem 2.** Choose any rate L > λ in advance. Every machine can be replaced by one that produces exactly the same record, costs as little more as desired, and in which every remaining-time law uses only the rates of the record and terms (polynomial in t)·exp(−Lt).

So one need not search over unseen decay rates, real or complex. In the worked example, a machine with an unseen oscillation costs 1.664488 per visit; a machine with 164 B states that uses only the rate L = 4 costs 1.664502.

## One condition instead of many

For the same records the conditions for all internal links combine into one. With suitable functionals P_f, put A(rf) = P_f + (log r)·e, where r > 0 and e reads a function at time zero. Then the link conditions hold exactly when A is monotone:

    (A(y) − A(x))(y − x) ≥ 0   for all x and y.

Together with one inequality per point for the links to A, this gives V as a maximum. Along any line segment, monotonicity becomes a condition on two functions of one variable, and this condition is necessary and sufficient.

## Why it works

Flows and times enter the balance equations linearly, and dissipation is convex in the flows. So once the possible states are fixed as points, the problem is linear in small pieces. The delicate part is to show that nothing is lost: the finite dual solutions stay bounded and have a limit, because each usable link occurs in some machine of finite cost. For Theorem 2, the unseen part of each remaining-time law is expanded in powers of t times exp(−Lt), and the small error at the end is cancelled by a ring of extra states that come in pairs of opposite sign.

## What the script checks

`python studies/cost-without-counting/check.py`

- A four-letter ring with a hidden loop, where the dual gives 2·log 3 and the hidden loop costs log 2 more. The equality of the two records is checked for all words, in exact fractions.
- The replacement of a complex pair of decay rates by L = 4, for five sizes up to 164 B states, with the record checked in exact fractions.

## Prior work

- [Boyle and Petersen](https://arxiv.org/abs/0907.1858) survey the linear description of hidden Markov records.
- [Fathi](https://zenodo.org/records/25439141) studies the same minimisation in discrete time, with two-sided bounds for particular records.
- [Aznagulov](https://arxiv.org/abs/2609.14623) characterises the cost when states have a positive price. [Qian](https://github.com/OpenRSI-Foundation/physics-commons/issues/7388) treats growing limits on states and rates. [Chen](https://github.com/OpenRSI-Foundation/physics-commons/issues/7582) gives a dual for two decay rates and asks for a general variational formula.
- [O'Cinneide](https://www.tandfonline.com/doi/abs/10.1080/15326349908807134) characterises which laws have a finite realisation, without regard to energy.

No match was found for an exact dual over all numbers of states.
