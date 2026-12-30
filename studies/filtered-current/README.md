# An unknown filter can conceal a three-state current

<!-- summary:start -->
**In short.** Even all third moments at all lags can agree for a circulating chain and an independent sequence. The ambiguity survives known output levels and nonnegative filters with no frequency zeros.

`self-checked` · `proof` · `computation` · `partly known` · [Networks and what observers can see](../../README.md#networks-and-what-observers-can-see) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

[Proof](PROOF.md) · [General criterion](CRITERION.md)

## Result

Correlations among three times are a standard way to find a circulating current. Suppose the measuring instrument smooths the signal in an unknown way. Then a three-state chain with a current of 1/26 and a sequence of **independent** draws can give identical third-order correlations at every lag.

This happens even when the three output values are known. The companion page gives an exact criterion for when such a confusion is possible.

## How it works

The circulating chain forgets its past after two steps, so few third-order correlations remain. They match those of independent samples passed through a two-step filter.

## Limits

The match concerns correlations of the signal after subtracting its mean. Means and second-order correlations are not matched. The criterion takes exact moments as input.

## What the script checks

[The script](check.py) verifies the example in rational arithmetic. An optional symbolic elimination in the criterion page uses SymPy.
