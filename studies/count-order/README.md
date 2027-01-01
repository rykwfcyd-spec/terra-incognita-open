# When do the last two population counts suffice?

<!-- summary:start -->
**In short.** Independent binary chains can produce counts of order zero, one, two or infinity. Order two requires exactly two people with reciprocal transition odds ratios. Group sizes give the minimum hidden state count.

`self-checked` · `proof` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## How many hidden states?

Observe only the total number of ones among independent stationary binary Markov chains. For person $i$, let $\alpha_i$ and $\beta_i$ be the probabilities of a one next time given zero and one respectively. Both lie strictly between zero and one. Put $r_i=\beta_i-\alpha_i$.

Group people with $r_i\ne0$ by identical transition matrices. If their group sizes are $n_g$, exactly $\prod_g(n_g+1)$ hidden states are necessary and sufficient to reproduce all count distributions. This includes models with random outputs conditional on the state. People with $r_i=0$ contribute independent output noise.

The [positive case](exact-memory.md) separates groups by applying commutators to the space of conditional word probabilities. The [general proof](signed-memory.md) uses the squared transition matrix and then separates opposite signs. Thus coinciding eigenvalues of the population transition matrix do not reduce the required number of states.

## How long a history?

The least Markov order is zero when all $r_i$ vanish and one when everyone has the same transition matrix with nonzero $r_i$. There is just one further finite case. For two people with both $r_i$ nonzero, order two occurs exactly when

$$
\prod_{i=1}^2\frac{\beta_i(1-\alpha_i)}{\alpha_i(1-\beta_i)}=1.
$$

Every other case requires arbitrarily long histories. This classifies [higher-order lumpability](https://arxiv.org/abs/1212.4375) at stationarity for this count observation. The proof tests all two-symbol blocks. A block of rank greater than one retains that rank on arbitrarily long alternating repetitions.

For example, let both people have stationary probability one half, with $r_1=1/2$ and $r_2=-1/2$. The count has zero correlation at lag one and correlation $1/4$ at lag two. Reading only every other count makes the process first order. The joint matrix of adjacent counts has rank two because counts zero and two give identical next-count laws and count one gives a different law. Using two counts on each side of the cut raises the rank to four. [An exact calculation](check.py) checks the block ranks and the rank of the joint distribution of two consecutive pairs of counts.

## The price of one more count

Take independent fair stationary bits with half retaining correlation r and half −r, for fixed 0 < r < 1. For even N sufficiently large, a fixed memory of h ≥ 2 counts gives minimum path TV of order min(1, √(H−h) / N^(h−1)) over H > h steps, sharing the true initial h counts. Thus the transition scale is N^(2h−2). The [fixed-memory proof](alternating.md) separates the balanced population from the exact two-person exception.

If the positive fraction q approaches one half, put D = |2q−1| + 1/N. When log H / log(1/D) diverges, the least memory for error at most one quarter is asymptotic to log H / (2 log(1/D)). The [uniform bounds](growing-memory.md) allow exponential factors in h. An [endpoint calculation](check.py) compares histories with identical intermediate counts.

[Definition 7 and Proposition 6](https://arxiv.org/pdf/1212.4375) describe the stationary order criterion. [Equations (6) and (7)](https://arxiv.org/pdf/1608.04637) give the conditional kernel and relative entropy rate used for comparison with the finite path bounds.
