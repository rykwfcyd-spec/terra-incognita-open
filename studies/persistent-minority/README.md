# How a nearly frozen minority changes the count path

<!-- summary:start -->
**In short.** The squared residual correlations summed over the observed lags determine the error of the best first-order count model. A single frozen person can prevent complete separation even when this signal diverges.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Residual correlations and deletion

Person i keeps the last bit with probability $r_i$ in [0,1] and otherwise draws a Bernoulli bit of parameter p, fixed strictly between zero and one. All choices are independent and the initial law is product equilibrium. Assume $a=\sum_i r_i/N\le 1-\delta$ for fixed positive δ. Compare counts at times 0 through H with homogeneous Markov counts sharing the initial distribution. Constants below depend only on p and δ.

For $n=H-1\ge1$, put $b_j=\sum_i(r_i-a)^2r_i^j/N$ and $A^2=n\sum_{j=0}^{n-1}b_j^2$. With 1 ≤ m ≤ N/2 slow people refreshing at rate s at most one half and the remaining majority redrawing every time, A has order $(m/N)\sqrt{n\min(n,1/s)}$, including s zero by continuity.

As N grows, require divergence of A even after removing up to B people with $n(1-r_i)\le B$, for each fixed B and every such choice. Recompute N and a after removal. If all others redraw every time, one frozen bit leaves a component of weight 1−p consisting of independent counts on N−1 people.

The [proof](PROOF.md) uses the [single-rate](slow-minority.md) and [multiple-rate](multiscale.md) bounds. The exact check compares residuals with a covariance difference and bounds overlap in the frozen example.

## Prior work

Pemantle and Peres supply a coupling for conditional sampling used in the background estimate. The criterion here concerns path distance after aggregating chains with no individual mixing bound.

[Source 1](https://arxiv.org/pdf/1108.0687)

The count covariance is the finite sum on [page 3 of Blondia and Geerts](https://fgeerts.github.io/pdf/GeertsB98.pdf#page=3), with frozen bits obtained by continuity.
