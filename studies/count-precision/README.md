# How many symbols preserve a count forecast?

<!-- summary:start -->
**In short.** At high precision, recording the joint law costs more than recording all future means up to a critical horizon. At the boundary the leading costs agree. A separate long-path comparison quantifies the savings from rereading the past.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Two ways to record a forecast

Each of n independent people retains a bit with a personal probability at most q < 1, otherwise drawing a fair bit. Start uniformly given the initial count. Observe counts alone. The retention variance V has order 1/√n.

**One report.** Fix today's count fraction away from both endpoints. Encode the past in a symbol. Given that symbol and today's count, predict h future counts jointly in total variation, or predict their means in units of √n. Take error n^(−t), with 1/2 < t < 1, and put T=t log n. Let h/T tend to a positive a and past length divided by T diverge, with both lengths at most a fixed power of log n. Require the guarantee for every history or allow conditional exceptions of probability at most exp(−βn) with β bounded below by a positive constant.

Under the [interval conditions](fine-horizon.md) the natural logarithm of the alphabet size has a [strict extra cost](fine-horizon-days.md) of order T² for the joint law precisely when a is below the unique solution of Δ(a)=1/(2t). The [variational formula](fine-horizon-tree.md) uses a map into three branches. The [general finite spectrum calculation](fine-memory.md) also applies outside this interval regime.

**Repeated prediction.** A different experiment reports a symbol before seeing today's count. Compare updating that symbol with rereading the archive at each step. First take the population and path limit at fixed accuracy and fixed √H V limit. Then increase precision or path scale. The [response determinant](response-determinant.md) uses a single past compatible with every tested present. The [interval example](reading-interval.md) and [rational calculation](check.py) bound both costs.

## Prior work

Zhang and Kileel bound covering numbers of regular sets. Here the lower bound must also realize response directions using one admissible count history.

[Source 1](https://arxiv.org/pdf/2311.05116)
