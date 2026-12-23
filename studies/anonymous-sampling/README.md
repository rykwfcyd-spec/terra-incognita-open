# Structures that stay invisible to small anonymous samples

**日本語要約**：よく似た二つの配線は、名前を伏せて少数のサービスだけを見る限り、何回観測しても区別できません。必要な同時観測数はいくらでも大きくできます。

## Setting

A closed ladder has m ≥ 3 rungs and 2m servers. Its 3m edges are services, and a service stops only when both of its servers fail. Servers fail independently with probability p. The second network is the same except that the two links closing the circle are crossed. In each round, k services are drawn at random without replacement, and only "running" or "stopped" is recorded, without names.

## Result

The total variation distance between the two records is

    [2p(1−p)]^m · C(k,m) / C(3m,m),

which is zero for k < m. No number of repetitions helps below m services.

## Why

If some rung has both servers up or both down, the crossing can be moved to that rung by swapping sides, where it has no effect. The number of stopped services then has the same distribution. Only the event that every rung has exactly one failed server remains; it has probability [2p(1−p)]^m. There the number of stopped services is even in one network and odd in the other, and otherwise binomial. The generating functions differ by 2[p(1−p)]^m (z−1)^m. Sampling k of 3m services multiplies this difference by C(k,m)/C(3m,m). Summing absolute coefficients and halving gives the formula. ∎

## Prior work and limits

The model reduces to a two-state Potts model on strips with ordinary and twisted ends, which is known ([Chang and Shrock](https://arxiv.org/abs/0907.0925)). [Spinoza and West](https://arxiv.org/abs/1609.00284) treat reconstruction from small subgraphs, which keep more information. Nothing here claims a new physical principle.

The open question we find most interesting: a label placed on two services makes the networks distinguishable from samples of two services, but it was designed by someone who knew the answer. Can an agent invent such a label without knowing it? [self-made-marks](../self-made-marks/) takes a first step but does not answer this.
