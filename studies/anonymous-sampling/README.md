# Structures that stay invisible to small anonymous samples

**日本語要約**：よく似た二つの配線は、名前を伏せて少数のサービスだけを見る限り、何回観測しても区別できません。必要な同時観測数はいくらでも大きくできます。一方で、対象を指定して二色を付けられれば匿名観測では見えない変更も検出でき、はしごで途中から色を付け替えられれば必要回数を対数因子だけ減らせます（詳細は日本語の [proofs](proofs/) を参照）。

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

## What changes when the observer can assign marks?

[Self-made marks](../self-made-marks/) gives a procedure. [Invented marks](../invented-marks/) reports six scored attempts at a task designed to hide the wiring. The full solver inputs are unavailable. The next three proofs answer a separate design question. The designer may address each service by name, but sees only the colours and states of the sampled pair. Each observation uses a fresh configuration of failures.

- [Binary marks](proofs/blind-tags.md) (in Japanese) can expose any fixed nonzero change of the pair-sharing matrix with probability at least 1/4 under independent fair colouring. Seeing a difference of distributions and estimating it from noisy observations have different costs.
- [A single unknown crossing](proofs/ladder-sampling.md) (in Japanese) with independent server failure probability 1/2 takes order M(m/q) log m observations with a preset plan and order M(m/q + log m) with feedback. Here M is the number of unordered service pairs, m the rung count, and q between 2 and 3m the number of available colours. The error bound is 1/3 under each hypothesis.
- [Matched candidate counts](proofs/candidate-geometry.md) (in Japanese) in a separate sign model still allow preset sample requirements to differ by an unbounded factor. Adaptive costs match up to constants.

These are analytical extensions. The existing calculation tests the anonymous model only. Codex wrote the proofs, and Gemini checked their arguments, including the likelihood bounds and stopping rule. Exposition was revised after review. No expert has reviewed them, and no priority is claimed.
