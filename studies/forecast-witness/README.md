# How many forecasts prove a reservoir cannot cope?

<!-- summary:start -->
**In short.** A reservoir operator sees the current inflow before choosing the release. Proving that no policy handles every forecast can require a Fibonacci number of forecasts, even with fixed equipment.

`self-checked` · `proof` · `partly known` · [Algorithms and computation](../../README.md#algorithms-and-computation) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

[Proof](PROOF.md)

## Result

A dam operator sees each period's inflow and then chooses a release. Several inflow forecasts are possible. Sometimes no operating rule can handle all of them. How many forecasts do you have to show to prove it?

Over T periods the worst case is the **Fibonacci number F(T+1)**, counting F(1)=F(2)=1. One reservoir with fixed limits reaches it at every horizon. Remove any single forecast from that set and a safe rule exists.

## How it works

Working backwards, each conflict comes from two bounds, and each bound comes either from the next period or from a jump of two periods. That gives the Fibonacci recursion.

## Limits

Time is discrete, the forecast set is finite and the only limits are storage, release and the change in release between periods.

## What the script checks

[The script](check.py) checks the forecast sets that reach the bound.
