# Rare moves can reveal entropy below order one

<!-- summary:start -->
**In short.** A walker moves switches among an infinite set of sites. If some symmetric walk can escape with finite mean travel cost, then every finite generating walk on this lamp group has positive Rényi entropy rate at every positive order below one. This can happen even when its Shannon entropy rate vanishes.

`self-checked` · `proof` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

## Why rare moves matter

Can a random walk have negligible information per step at order one while retaining a positive rate at every lower positive order? Consider a group moving lamps on an infinite orbit. Assume some symmetric law on the base group has finite first word moment and a positive chance of never returning to the starting site. The actual steps may couple motion and switching. They need only have finite support and generate the wreath product as a semigroup.

Group ordinary steps into blocks. Replace a fraction $`t`$ of the blocks by words spelling the transient moves. The cost in relative entropy is at most proportional to $`t`$. The chance of escaping, divided by $`t`$, tends to infinity. Fresh sites therefore supply more independent lamp choices than the cost of the replacements can absorb at any fixed order $`0<a<1`$.

[The proof](PROOF.md) derives the cost bound in Section 2, the escape estimate in Section 3 and the independent choices in Section 4. [A finite calculation](check.py) illustrates the difference between length entropy and spelling cost.

## A zero Shannon rate

In the [Bartholdi–Erschler example](https://arxiv.org/pdf/1107.5499#page=13), all finitely supported generating walks have zero Shannon rate. Monotonicity then gives zero at every higher order. The positive rates occur precisely on $`(0,1)`$. This excludes that family as an answer to the [question of Golubeva, Pan and Tamuz](https://www.tamuz.caltech.edu/papers/renyi.pdf#page=4). For lamps over the ordinary integer line, the required transient law does not exist, as [Section 6](PROOF.md#6-limits) explains.
