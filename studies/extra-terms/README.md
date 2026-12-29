# The number of extra terms that agree does not tell which guessed recurrence will fail

<!-- summary:start -->
**In short.** When a rule is guessed from the first terms of a number sequence, extra terms that agree are taken as support. Across sequences in the OEIS database, the number of such terms did not predict at all which guesses would fail later: its score was 0.50, the same as chance. The amount of information in those terms, counted in bits, scored 0.86.

`self-checked` · `data` · `no match found` · [Algorithms and computation](../../README.md#algorithms-and-computation) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

![Share of guesses that fail in five groups of sequences. Sorted by the number of extra terms the groups differ little; sorted by bits, most failures fall into the group with the fewest bits.](figure.svg)

## Question

A linear recurrence of order L is fixed by 2L terms of a sequence. If it also reproduces further terms, these *extra terms* count as support. Suppose we have guesses for many sequences. Does the number of extra terms tell which of them will fail later?

## Method

For a sequence with N listed terms in the [On-Line Encyclopedia of Integer Sequences](https://oeis.org/), take the shortest recurrence that fits all listed terms and test it on the long table of the same sequence, which has many more terms. The 1,800 sequences are a random choice among those with at least six extra terms and a table file at least three times as large as the listing; finite sequences, tables read by rows, decimal expansions of constants, withdrawn entries, table files above 400 kB and entries with a stated conjecture are left out.

The comparison is across sequences. Changing the required length also changes which sequences qualify, so these scores do not measure the effect of revealing more terms of a fixed sequence.

A sign is scored by the chance that a guess that fails looks worse than a guess that holds: 0.5 is chance, 1 is perfect. Intervals are 95%, from resampling families of sequences with the same name up to numbers.

The *bits* of a term are the binary digits of its absolute value plus one for the sign, added up over all extra terms.

## Results

225 of the 1,800 guesses fail.

| sign of failure | score |
|---|---|
| fewer extra terms | **0.50** (0.45 to 0.57) |
| fewer bits in the extra terms | **0.86** (0.77 to 0.93) |
| higher order of the recurrence | 0.83 (0.70 to 0.92) |

Of 456 guesses of order 4 or 5 none fails; of 210 guesses of order 16 or more, 64% do.

## A second set

The score for bits was noticed in these data. It was then tested on other sequences: guess from the first half of the listed terms and test on the second half, keeping guesses with at least four extra terms and coefficients below 2³⁰. The prediction, fixed beforehand, was a score of at least 0.75 for bits, above that of extra terms by at least 0.10, and an advantage of bits within each of three classes of length.

| listed terms | guesses | fewer extra terms | fewer bits |
|---|---|---|---|
| all | 31,481 | **0.50** (0.46 to 0.54) | **0.76** (0.71 to 0.80) |
| 16 to 31 | 10,121 | 0.60 (0.45 to 0.63) | 0.70 (0.60 to 0.86) |
| 32 to 63 | 14,098 | 0.62 (0.58 to 0.66) | 0.75 (0.71 to 0.80) |
| 64 or more | 7,262 | 0.74 (0.71 to 0.76) | 0.70 (0.65 to 0.73) |

Over all sequences the prediction holds. In the class of the longest listings it fails: there extra terms do slightly better than bits. Bits are the better measure for comparing sequences of different kinds, not in every group of similar ones.

## Within one sequence, more terms do help

For sequences with at least 90 listed terms, guess from the first m terms and test up to term 2m. The share of guesses that fail:

| order | m = 16 | m = 22 | m = 32 | m = 45 |
|---|---|---|---|---|
| 3 | 24% | 12% | 4% | 1% |
| 4 or 5 | 35% | 14% | 4% | 2% |

## Why

The database limits the length of an entry, so sequences with small terms list more of them. In the first set, a term has a median of 36 bits in the quarter with the fewest extra terms and 9 in the quarter with the most. Many extra terms are then many weak tests, few extra terms are few strong ones, and the two effects cancel.

## What follows

When guesses for different sequences are ranked, for example the output of an automatic search, sort them by bits or by order, not by the number of extra terms. Within one sequence, further terms remain good support.

## Prior work

[Kauers and Koutschan (2022)](https://arxiv.org/abs/2202.07966) guess recurrences from few terms and use small coefficients as further support. That a guess may be wrong and that extra terms count as support is common knowledge; here the strength of these signs is measured on real sequences.

## Data

Terms and names from the OEIS of December 2026 ([licence](https://oeis.org/LICENSE)), long tables from its public repository. `data.npz` holds sequence numbers and the derived counts; `build.py` makes it.
