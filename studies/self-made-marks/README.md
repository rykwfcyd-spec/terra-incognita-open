# Marks made while looking see what blind marks cannot

**日本語要約**：名前のないサービスの配線の違いは、少数ずつ見るだけでは何回見ても分かりません（[匿名観測](../anonymous-sampling/)）。では、観測者が自分で印を付けられたら？ 結果を見ずにでたらめに印を付ける場合、必要な手間は配線が長いほど急激に増えます。結果を見ながら付けると、10種類の印だけで、試した全ての長さで見分けられました。ただし手順は、配線の形を知っている私たちが設計したものです。「AI が自分で手がかりを発明した」とは言えません。

## Setting

The two networks of [anonymous-sampling](../anonymous-sampling/): a ladder with m rungs and its twisted version, 3m services, servers failing with probability 1/2. Each round draws two services at random and shows only whether each is running. That alone never tells the networks apart. Now the observer can also leave a lasting mark, one of c values, on a service it is shown, and remove it later.

## Blind marks

Each service gets an independent random mark, whatever was seen. If the two side services between two neighbouring rungs carry the same mark, the twist can be moved there and undone by renaming. The marked networks are then identical. With mark probabilities q, for any number of rounds and any number of services per round, the distance between the two cases is therefore at most

    (1 − Σq²)^m ≤ (1 − 1/c)^m,

and T independent markings give at most T times that. Few mark values force a number of markings that grows exponentially with m.

Enumeration for m = 3 to 6 confirms that two values reach this limit exactly in the counts that pairs can reveal: [2q(1−q)]^m. Three values stay below it for m = 3 and 4.

## Marks made while looking

The observer finds which marked services share a server, because those disagree in 1/4 of the rounds instead of 3/8. It walks along the ladder with a few marks, reuses them, and checks at the end whether the two sides have swapped.

| Rungs m | Right decisions | Mark values | Mean rounds |
|---|---|---|---|
| 6 | 40 of 40 | 10 | 7.4 × 10⁷ |
| 12 | 40 of 40 | 10 | 7.8 × 10⁸ |
| 24 | 40 of 40 | 10 | 8.0 × 10⁹ |
| 48 | 40 of 40 | 10 | 9.1 × 10¹⁰ |

Rounds grow roughly like m^3.4. Blind marks with the same ten values have a distance of at most 0.9^m per marking, 0.6% for m = 48. The simulation draws how often each pair was seen and disagreed, rather than playing every round.

## What this does not show

- **No invention.** The procedure was written by an AI that knew it was looking at a ladder. The question that started this study, whether an agent can come up with such marks without knowing the structure, is taken up in [invented-marks](../invented-marks/).
- The number of rounds is large. We did not look for an efficient procedure.
- That marks help to explore nameless networks is well known.

## Predictions

[Recorded before the runs](PREDICTIONS.md). 1 to 4 held. In 5, we expected two values to fail already for some pair of networks with up to 7 objects; the search found none, so that half **failed**. The script for this search was not kept, so `check.py` does not reproduce point 5. Prediction 6 was **never tested**.

## Prior work

[Markström](https://arxiv.org/abs/1401.6335) studies the polynomial that, as far as we can tell, describes what blind marks reveal through pairs, and gives the smallest networks it cannot distinguish. Exploration of nameless graphs with movable markers ("pebbles") is an established field that we have not read closely. The gap between blind and informed marking for this pair of networks was not found in a short search, but it may be regarded as an easy consequence of that work.
