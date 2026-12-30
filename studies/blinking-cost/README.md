# Sharp dissipation bounds for a blinking ring

<!-- summary:start -->
**In short.** Only one site of a biased three-state ring is bright. Its entire signal looks the same backwards. Converging bounds determine the least dissipation compatible with that signal even when the hidden state count is unrestricted.

`self-checked` · `proof` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

[Proof](PROOF.md) · [Finite program](PROGRAM.md) · [Strict gap](GAP.md) · [Four states beat three](INSERTION.md) · [Exact correction](CORRECTION.md)

## Result

Three states form a ring that turns faster one way than the other. A lamp is lit in one of them. The record of its flashes looks the same backwards, yet a ring that turns must dissipate energy. How little could **any** finite machine dissipate while producing exactly this record?

The study brackets the least possible cost from above and below for every bias of the ring. With programs of size N the width shrinks like log N/√N. The cost lies strictly below that of the three-state ring and strictly above a simple explicit bound.

## How it works

Each dark interval can be treated separately, which turns the question into a finite optimization over flows. A small correction to the waiting times then makes the resulting machine match the whole record exactly.

## Limits

The programs can be very large. The bounds locate the infimum and leave open whether a finite machine attains it.

## What the script checks

[The script](check.py) checks the formulas on a small case.
