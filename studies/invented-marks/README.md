# How a local AI sorted boxes with different numbers of marks

**日本語要約**　名前のない部品が入った箱を二種類に分ける課題で、最初の3回は過去の結果が入力に混じったため除外しました。残る6回の記録を再採点すると、部品12個・印64種類では3回とも正解、部品24個・印10種類では誤答2回と時間切れ1回でした。部品数も変わるため、印の数だけで差を説明できません。各回の入力全文と対話記録は未収録で、過去の解法が見えていなかったかは独立に確認できません。ここでの「再現済み」は保存された回答の採点と課題の計算に限ります。

## Question

In [self-made-marks](../self-made-marks/), marks made a hidden difference visible, but the procedure came from an AI that knew the structure. Can an AI that does not know it find a way by itself?

## Task

Six boxes of nameless items, two kinds, sort them. Each look shows two random items and whether each is on or off. Without marks both kinds give exactly the same probabilities. The solver may put marks on items and change them. The [device description](device.py) mentions hidden links without explaining the wiring. It supplies only part of the context a solver could see.

- Level A used 12 items and 64 mark values. All three first answers were right.
- Level B used 24 items and 10 mark values. Two answers were wrong and one run timed out.

The solver was a local 30B model with one hour per run. [Run summaries](runs.json) cover all nine attempts, including three void ones.

## What the records can establish

The **reproduced** status covers the scoring and the device calculations. The release contains the task description, the [plan and later notes](PREDICTIONS.md), and the answers, target groupings where available, and call counts in the run summaries. It omits the full input sent to each session and the conversations. Readers cannot independently verify the absence of hints, reconstruct the strategies from the summaries, or infer that new runs would produce the same scores.

## Strategies reported by the experimenter

The descriptions below come from the experimenter’s account of the sessions.

**Level A.** Each time it gave every item its own mark, read off which pairs are linked, and compared the resulting networks. This took 4 to 6 minutes.

**Level B.** Each time it noticed that marks can be erased and used again, thousands of times. But it collected local features: patterns among nine random items, or the surroundings of one item. These hardly help here:

- The surroundings of an item look the same in both kinds. In both, 8 of 24 items lie in two rings of four and 16 in one.
- Only about 0.235% of random sets of nine items can show any difference at all.

The difference lies in how the ring closes as a whole. One way to detect it is to carry marks along step by step. `check.py` does this with nine marks and solves the same task, so level B is possible.

**Noise read as signal.** Run 9 counted how often an item lies in two rings of four and split the boxes by the result, from 1 in 12 to 7 in 12. The true share is 1 in 3 for every box. Its reasoning says the chosen split "fits beautifully". It gave medium confidence. Run 7 also chose the split that agreed best with several noisy counts, with about 60% confidence.

## Three void runs

The first three runs, all correct, do not count. The installation had added the beginning of earlier results to the job text, including part of the method. The experimenter reported checking the repeat inputs and finding no further disclosure of the method. Some later runs could see an earlier title and a fixed sentence. The [dated notes](PREDICTIONS.md) document the exclusion rule and the reported checks.

In run 7 the connection to the device failed for about ten seconds. The solver tried again and completed its planned observations, so the run counts.

## Independent check of the recorded decisions

事前条件に照らし、A は達成、B は今回のモデルと制限時間では未達と判定します。回答の採点を再現しました。モデルを再実行した結果ではありません。

Codex rescored [the nine records](runs.json) against [the dated rules](PREDICTIONS.md). Compare each box with box zero, so swapping both group names does not change a score. Exclude runs 1–3 because of leakage. Runs 4 and 6 match directly and 5 matches after swapping. Runs 7 and 9 disagree even after a swap. Run 8 has no answer and counts as a failure. Thus A clears the two-success threshold and B meets the zero-success rule. With uniform sampling of the 62 nonconstant bit strings, a fixed valid partition has probability 1/31. Three independent blind guesses would all pass with probability 1/29,791. The summaries alone cannot establish independence.

The 3,072 nine-item subsets meeting all eight side positions consist of 8·2⁸ choices with one rung, plus 8·2⁷ choices with one double side. This counts opportunities to see the twist, not successful classifications.

## What this does not show

- Success at level A is not an invention. Naming things is an old idea and the interface offers marks.
- Failure at level B says something about this model and this time limit only.
- Level B is larger as well as shorter of marks, so the cause of the failure is not isolated.

## Prior work

Several recent studies let language models discover hidden networks by experiment, for example [IGDA](https://arxiv.org/abs/2502.17189) and [LLM-AutoSciLab](https://arxiv.org/abs/2605.24043). We know them only from search results. We found none in which the objects have no names and the solver has to mark them, but the search was short.
