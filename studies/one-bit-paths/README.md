# One bit rewritten from a count history

<!-- summary:start -->
**In short.** A recorder may overwrite a bit, update it using its old value, or reread all previous counts. At the critical time scale the three optimal path errors are strictly ordered exactly when positive retention carries some of the limiting variance.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## What the recorder can read

Each individual independently keeps a binary state or redraws a fair bit. Start at equilibrium and keep retention rates uniformly below one. Share the first two counts with the predictor. At each later step it sees the current count and one bit written before that count was known.

The [overwrite rule](bit-path.md) uses only the last count to write the bit. A [recurrent recorder](recurrent-bit.md) can also keep or flip the old bit. The [archive rule](PROOF.md) reads the entire past when writing. The records are deterministic and the recurrent update is time-homogeneous. Each predictor uses one transition kernel throughout.

Let V be the variance of retention rates. Take population and horizon H to infinity, with V tending to zero and V√H tending to a finite positive number. Assume the mean rate and the distribution weighted by squared deviations converge. If the latter has positive mean, rereading gives the smallest error and overwriting the largest, with both gaps strict. Otherwise the errors coincide. At either endpoint of the time scale all three limits coincide.

The [switching argument](bit-crossing.md) ensures that a recurrent bit can improve on overwriting. The [integer bounds](bit_crossing.py) use a [C++17 subdivision](boxes.cpp). The check needs a C++17 compiler on the executable search path. On Windows use a Visual Studio developer shell.

## Prior work

Wood, Linder and Yüksel study zero-delay reconstruction of a finite Markov source. Berg and colleagues study estimation of an independent Bernoulli parameter by a time-invariant finite-state machine. Here a single transition rule generates a count trajectory and the comparison is in total variation.

[Source 1](https://arxiv.org/abs/1606.09135) · [Source 2](https://proceedings.mlr.press/v134/berg21a.html)
